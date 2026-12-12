// This software is part of github.com/waynebhayes/BLANT, and is Copyright(C) Wayne B. Hayes 2025, under the GNU LGPL 3.0
// (GNU Lesser General Public License, version 3, 2007), a copy of which is contained at the top of the repo.
#include <sys/file.h>
#include <sys/mman.h>
#include <assert.h>
#include <string.h>
#include "blant.h"
#include "tinygraph.h"

const char* _BLANT_DIR = DEFAULT_BLANT_DIR;
const char* _CANON_DIR = DEFAULT_CANON_DIR;

void SetBlantDirs(void) {
    char* temp = getenv("BLANT_DIR");
    if (temp)
	_BLANT_DIR = Strdup(temp); // can't assume the string returned by getetv never changes, so copy it.
    temp = getenv("BLANT_CANON_DIR");
    if (temp)
	_CANON_DIR = Strdup(temp);
}

// Given a TINY_GRAPH and k, return the integer ID created from one triangle (upper or lower) of the adjacency matrix.
Gint_type TinyGraph2Int(TINY_GRAPH *g, int k)
{
    int i, j, bitPos=0;
    Gint_type Gint = 0, bit;
	Gint=0;
    for(i=k-1;i>=0;i--)
    {
	#if LOWER_TRIANGLE
	for(j=(g->directed ? k-1 : i-!SELF_LOOPS);j>=0;j--)
	#else
	for(j=k-1;j>=(g->directed ? 0 : i+!SELF_LOOPS);j--)
	#endif
	{
	    if(i==j&&!SELF_LOOPS) continue;
	    if(TinyGraphAreConnected(g,i,j))
	    {
	        bit = (((Gint_type)1) << bitPos);
	        Gint |= bit;
	    }
	    bitPos++;
	    assert(bitPos < 8*sizeof(Gint_type)); // technically they could be equal... change when that happens
	}
    }
    return Gint;
}

// Count NBE or EBE expansion paths with subset DP. EBE weights an addition
// by the number of edges from the added node to the current set.
Gint_type ComputeExpansionAlpha(TINY_GRAPH *g, int k, Boolean edgeBased)
{
    size_t numSubsets = (size_t)1 << k;
    Gint_type *dp = Calloc(numSubsets, sizeof(*dp)); // dp[mask] counts ways to finish from the selected node set.
    TSET adjacent[k];
    int i, j;

    for (i = 0; i < k; i++) {
        adjacent[i] = TSET_NULLSET;
        for (j = 0; j < k; j++)
            if (TinyGraphAreConnected(g, i, j)) TSetAdd(adjacent[i], j);
    }

    size_t full = numSubsets - 1;
    dp[full] = 1;
    for (size_t subset = full; subset-- > 0;) {
        TSET seen = (TSET)subset, frontier = TSET_NULLSET;
        for (i = 0; i < k; i++)
            if (TSetIn(seen, i)) frontier |= adjacent[i];
        frontier &= (TSET)~seen; // Nodes adjacent to the current set but not yet selected.
        for (i = 0; i < k; i++) {
            if (!TSetIn(frontier, i)) continue;
            size_t next = subset | ((size_t)1 << i);
            if (edgeBased) // EBE counts each edge from the added node into seen as a choice.
                dp[subset] +=
                    TSetCardinality(TSetIntersect(adjacent[i], seen)) *
                    dp[next];
            else
                dp[subset] += dp[next];
        }
    }

    Gint_type total = 0;
    for (i = 0; i < k; i++)
        for (j = i + 1; j < k; j++)
            if (TSetIn(adjacent[i], j))
                total += dp[((size_t)1 << i) | ((size_t)1 << j)]; // Sum over all starting edges.
    Free(dp);
    return total;
}

// Count MCMC path alphas with subset DP. A path adds one node next to an end
// of its last edge, so the number of ways to finish depends only on the node
// set (mask) and on the pair of ends (u,v). Adding a node grows the mask, so
// masks are filled from the full set down, before the entries they read.
// Each path of k nodes is counted once per edge, so the total is halved.
Gint_type ComputeMCMCAlpha(TINY_GRAPH *g, int k)
{
    size_t full = ((size_t)1 << k) - 1, mask;
    Gint_type (*dp)[MAX_K][MAX_K]; // dp[mask][u][v], both orders of the ends
    char adj[MAX_K][MAX_K];
    Gint_type total = 0;
    int u, v, x;

    if (k > MAX_K) // dp and adj are sized by MAX_K
	Fatal("ComputeMCMCAlpha: k=%d is more than MAX_K=%d\n", k, MAX_K);

    dp = Malloc((full + 1) * sizeof(*dp));
    for (u = 0; u < k; u++)
	for (v = 0; v < k; v++)
	    adj[u][v] = TinyGraphAreConnected(g, u, v) != 0; // it returns a bit mask

    for (mask = full; mask > 0; mask--) {
	for (u = 0; u < k; u++) {
	    if (!(mask & ((size_t)1 << u))) continue;
	    for (v = u + 1; v < k; v++) {
		if (!(mask & ((size_t)1 << v)) || !adj[u][v]) continue;
		Gint_type paths = (mask == full); // all nodes used: one way to stop
		for (x = 0; x < k; x++) {
		    if (mask & ((size_t)1 << x)) continue;
		    if (adj[u][x]) paths += dp[mask | ((size_t)1 << x)][u][x];
		    if (adj[v][x]) paths += dp[mask | ((size_t)1 << x)][x][v];
		}
		dp[mask][u][v] = dp[mask][v][u] = paths;
	    }
	}
    }

    for (u = 0; u < k; u++)
	for (v = u + 1; v < k; v++)
	    if (adj[u][v])
		total += dp[((size_t)1 << u) | ((size_t)1 << v)][u][v]; // sum over starting edges
    Free(dp);
    return total / 2;
}

/*
** Decode an integer into a TinyGraph.
** Respects G->directed (directed vs. undirected) and SELF_LOOPS for self-loop handling.
*/
void Int2TinyGraph(TINY_GRAPH* G, Gint_type Gint)
{
    int i, j, bitPos=0, k = G->n;
    Gint_type Gint2 = Gint;  // Gint2 has bits nuked as they're used, so when it's zero we can stop.
    TinyGraphEdgesAllDelete(G);
	for(i=k-1;i>=0;i--){
	#if LOWER_TRIANGLE
	for(j=(G->directed ? k-1 : i-!SELF_LOOPS);j>=0;j--)
	#else
	for(j=k-1;j>=(G->directed ? 0 : i+!SELF_LOOPS);j--)
	#endif
	{
	    if(i==j && !G->selfLoops) continue;
	    if(!Gint2) break;
	    Gint_type bit = (((Gint_type)1) << bitPos);
	    if(Gint & bit) TinyGraphConnect(G,i,j);

	    Gint2 &= ~bit;
	    bitPos++;
	    //assert(bitPos < 8*sizeof(Gint_type)); // technically they could be equal... change when that happens
	}
    	if(!Gint2) break;
    }
}

/*
** Given a pre-allocated filename buffer, a 256MB aligned array K, num nodes k
** Mmap the canon_map binary file to the aligned array.
*/
#if !DYNAMIC_CANON_MAP
Gordinal_type* mapCanonMap(char* BUF, Gordinal_type *K, int k, Boolean directed) {
#if SELF_LOOPS
    if (k > 7) Fatal("cannot have k>7 when SELF_LOOPS");
    int Bk = (1U <<(k*(k+1)/2));
#else
    int Bk = (1U <<(k*(k-1)/2));
#endif
    if(directed) Bk = (1U <<(k*(k-1)));
    if(directed) sprintf(BUF, "%s/%s/directed/canon_map%d.bin", _BLANT_DIR, _CANON_DIR, k);
    else sprintf(BUF, "%s/%s/canon_map%d.bin", _BLANT_DIR, _CANON_DIR, k);
    int Kfd = open(BUF, 0*O_RDONLY);
    if(Kfd <= 0) return NULL;
    //short int *Kf = Mmap(K, Bk*sizeof(short int), Kfd); // Using Mmap will cause error due to MAP_FIXED flag
    Gordinal_type *Kf = (Gordinal_type*) mmap(K, sizeof(Gordinal_type)*Bk, PROT_READ, MAP_PRIVATE, Kfd, 0);
    assert(Kf != MAP_FAILED);
    return Kf;
}

SET *canonListPopulate(char *BUF, Gint_type *canon_list, int k, char *canon_num_edges, Boolean directed) {
    if(directed) sprintf(BUF, "%s/%s/directed/canon_list%d.txt", _BLANT_DIR, _CANON_DIR, k);
    else sprintf(BUF, "%s/%s/canon_list%d.txt", _BLANT_DIR, _CANON_DIR, k);
    FILE *fp_ord=fopen(BUF, "r");
    if(!fp_ord) Fatal("cannot find %s\n", BUF);
    Gordinal_type numCanon=0, i;
    int connected;
    if(1!=fscanf(fp_ord, GORDINAL_FMT "\n",&numCanon) || numCanon==0) Fatal("canonListPopulate failed to read numCanon");
    if(numCanon > MAX_CANONICALS)
	Apology("numCanon from canon_list%d.txt is %d but MAX_CANONICALS is %d", k, numCanon, MAX_CANONICALS);
    SET *connectedCanonicals = SetAlloc(numCanon);
    for(i=0; i<numCanon; i++) {
	char buf[BUFSIZ], *tmp;
	tmp = fgets(buf, sizeof(buf), fp_ord);
	assert(tmp == buf);
	int len = strlen(buf);
	assert(buf[len] == '\0' && buf[len-1] == '\n');
	if(3!=sscanf(buf, GINT_FMT "\t%d %hhd", &canon_list[i], &connected, &canon_num_edges[i]))
	    Fatal("canonListPopulate: failed to read 3 inputs from line %d", i);
	if(connected) SetAdd(connectedCanonicals, i);
    }
    fclose(fp_ord);
    return connectedCanonicals;
}

Gint_type orbitListPopulate(char *BUF,
	Gint_type orbit_list[MAX_CANONICALS][MAX_K],
	Gordinal_type orbit_canon_mapping[MAX_ORBITS],
	char orbit_canon_node_mapping[MAX_ORBITS],
	Gordinal_type numCanon, int k, Boolean directed) {
	if(directed) sprintf(BUF, "%s/%s/directed/orbit_map%d.txt", _BLANT_DIR, _CANON_DIR, k);
	else sprintf(BUF, "%s/%s/orbit_map%d.txt", _BLANT_DIR, _CANON_DIR, k);
    FILE *fp_ord=fopen(BUF, "r");
    if(!fp_ord) Fatal("cannot find %s\n", BUF);
    Gint_type o, numOrbits;
    if(1!=fscanf(fp_ord, GINT_FMT, &numOrbits)) Fatal("orbitListPopulate failed to read numOrbits");
    if(numOrbits > MAX_ORBITS)
	Apology("numOrbits from orbit_map%d.txt is %d, but MAX_ORBITS is %d", k, numCanon, MAX_ORBITS);
    for(o=0;o<numOrbits;o++)
	orbit_canon_node_mapping[o] = -1;
    Gordinal_type c; int j;
    for(c=0; c<numCanon; c++) for(j=0; j<k; j++) {
	if(1!=fscanf(fp_ord, GINT_FMT, &orbit_list[c][j])) Fatal("orbitListPopulate: failed to read canon %d", c);
	orbit_canon_mapping[orbit_list[c][j]] = c;
	if(orbit_canon_node_mapping[orbit_list[c][j]] < 0)
	    orbit_canon_node_mapping[orbit_list[c][j]] = j;
    }
    fclose(fp_ord);
    return numOrbits;
}
void orcaOrbitMappingPopulate(char *BUF, int orca_orbit_mapping[58], int k) {
    assert(k<=5);
    sprintf(BUF, "%s/%s/orca_orbit_mapping%d.txt", _BLANT_DIR, "orca_jesse_blant_table", k);
    FILE *fp_ord=fopen(BUF, "r");
    if(fp_ord) {
	int numOrbits, i;
	if(1!=fscanf(fp_ord, "%d", &numOrbits)) Fatal("orcaOrbitMappingPopulate: failed to read numOrbits");
	for(i=0; i<numOrbits; i++) if(1!=fscanf(fp_ord, "%d", &orca_orbit_mapping[i]))
	    Fatal("orcaOrbitMappingPopulate: failed to read mapping %d", i);
    }
}
#endif
