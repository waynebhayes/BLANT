// This software is part of github.com/waynebhayes/BLANT, and is Copyright(C) Wayne B. Hayes 2025, under the GNU LGPL 3.0
// (GNU Lesser General Public License, version 3, 2007), a copy of which is contained at the top of the repo.


// Warning: setting PA = 0 and ND = 1 turns of ALL checking... but could make this up to 10x faster
#define PARANOID_ASSERTS 0
#define NDEBUG 1
#include "communities.h"
#include "structs.h"
#include "measures.h"
#include <stdio.h>
#include "misc.h"
#include "rand48.h"
#include "graph.h"
#include "sets.h"
#include "sim_anneal.h"
//#include "pthread.h"
#include "scoreopts.c"
#include "unistd.h"
#include <sys/mman.h>
#include <sys/wait.h>


#define VERBOSE 0 // 0 = no noisy outpt, 3 = lots, 1..2 is intermediate
#define DEBUG 0
// Which perturbations PerturbPartition uses:
#define PERTURB_ALL 0 // move, swap, or move a pair of neighbors, which can create or delete a community (see MovePair)
#define MOVE_ONLY 1 // only move (the old MOVE_ONLY 1)
#define MOVE_SWAP 2 // move or swap, 50/50
#define PERTURB_MODE MOVE_SWAP // the default; choose another at run time with -m all|move|swap
static int _perturbMode = PERTURB_MODE;
static const char *_perturbModeName[] = {"all", "move", "swap"}; // indexed by PERTURB_ALL, MOVE_ONLY, MOVE_SWAP
#define PRINT_ALL_COMMUNITIES 1  // Prints out all the community info at the end of the program execution
#define PRINT_ITERS 0  // Prints out iters per second on terminal (Note: Is quite expensive)
#define PRINT_ALL_SCORES 1 // Prints out the scores of the partition based on all the functions I've implemented
// Random numbers come from libwayne's Drand48(): the same stream as drand48() (which libwayne also provides, so
// its annealer shares it), but inlined, which matters with ~5 draws per iteration.

/************************** Community routines *******************/

static unsigned long _iterFactor = 60000; // will run for _iterFactor * G->numEdges iterations; set with -n
static double _tolerance = 0; // >0: let libwayne choose the iterations per temperature (SimAnnealSetTolerance); set with -T

double (*pCommunityScore)(PARTITION * P, COMMUNITY * C, int fakeN) = NULL;  
//static int num_threads; 

COMMUNITY *CommunityAlloc(GRAPH *G, int id){
    COMMUNITY *C = Calloc(sizeof(COMMUNITY), 1);
    C->id = id; 
    C->score = 0;
    C->n = 0;
    C->G = G;
    C->edgesIn = 0;
    C->edgesOut = 0;
    C->nodeSet = Calloc(sizeof(int), G->n);
    return C;
}

void CommunityFree(COMMUNITY *C) {
    Free(C->nodeSet);
    C->G = NULL;
#if DEBUG
    printf("Freeing Com %d, %p\n", C->id, C);
#endif
    Free(C);
}

// Prints each node by its name in the input file (G->name), not by its internal index: the graph is read with node
// names, so internal indices are in order of first appearance in the file and don't match the file's labels.
void PrintCommunity(COMMUNITY * C){
    for(int i = 0; i < C->n; ++i){
	printf("%s ", C->G->name[C->nodeSet[i]]);
    }
    printf("\n");
}


// Make sure to do error checking outside of CommunityAddNode
COMMUNITY *CommunityAddNode(COMMUNITY *C, PARTITION * P, int node) {
#if DEBUG
    printf("Add C %d, node %d, before size = %d\n", C->id, node, C->n);
#endif 
    C->nodeSet[C->n] = node;
    P->whichMember[node] = C->n;
    P->whichCommunity[node] = C->id;
    ++C->n;

    return C;
}

// Similarily, error check DelNode as well outside 
COMMUNITY *CommunityDelNode(COMMUNITY *C, PARTITION * P, int node) {
#if DEBUG
    printf("Del C %d, node %d, In com %d index %d\n", C->id, node, P->whichCommunity[node], P->whichMember[node]);
#endif
    int index = P->whichMember[node];
    if(index != C->n - 1){
	int last = C->nodeSet[C->n-1];
	C->nodeSet[index] = last;
	P->whichMember[last] = index;
    }
    --C->n;  
    return C;
}

// All move operations are based off of this function
// Repeadetely call this to handle all edgesIn + out
static void MoveOneNode(PARTITION * P, int node, int dest){  
    COMMUNITY * oldCom = P->C[P->whichCommunity[node]];
    COMMUNITY * newCom = P->C[dest];
    GRAPH * G = P->G;

#if DEBUG
    // Recomputing both communities' edge counts from scratch on every move costs far more than the move itself,
    // so only do it when checking everything. SAR still checks every community's counts every 1%.
    int actualOldIn = CommunityEdgeCount(P, oldCom);
    int actualOldOut = CommunityEdgeOutwards(P, oldCom);

    int actualNewIn = CommunityEdgeCount(P, newCom);
    int actualNewOut = CommunityEdgeOutwards(P, newCom);

    int fail = 0;
    if(oldCom->edgesIn != actualOldIn){
	printf("ERROR: oldCom %d IN stored %d vs actual %d\n", oldCom->id, oldCom->edgesIn, actualOldIn);
	fail = 1;
    }
    if(oldCom->edgesOut != actualOldOut){
	printf("ERROR: oldCom %d OUT stored %d vs actual %d\n", oldCom->id, oldCom->edgesOut, actualOldOut);
	fail = 1;
    }

    if(newCom->edgesIn != actualNewIn){
	printf("ERROR: newCom %d IN stored %d vs actual %d\n", newCom->id, newCom->edgesIn, actualNewIn);
	fail = 1;
    }
    if(newCom->edgesOut != actualNewOut){
	printf("ERROR: newCom %d OUT stored %d vs actual %d\n", newCom->id, newCom->edgesOut, actualNewOut);
	fail = 1;
    }
    if(fail){
	exit(1);
    }
#endif


#if VERBOSE > 2
    printf("node %d, org %d, dest %d\n", node, P->whichCommunity[node], dest);
    printf("BEFORE\noc in %d, oc out %d, nc in %d, nc out %d\n", oldCom->edgesIn, oldCom->edgesOut, newCom->edgesIn, newCom->edgesOut); 
#endif
    int old = 0, new = 0;
#if !DEBUG
    // Branch-free version of the DEBUG loop below (which is the readable reference). Neighbors' communities are
    // effectively random, so the if/else-if chain mispredicted on most neighbors; here each neighbor just adds 0 or 1
    // to every counter. Counting into locals also lets the compiler keep them in registers, which it can't do with
    // oldCom->edgesIn etc. since they might alias whichCommunity.
    const int oc = oldCom->id, nc = newCom->id, *wc = P->whichCommunity;
    const unsigned char *visited = P->visited, *marked = P->marked;
    const unsigned *nbr = G->neighbor[node];
    int dOldIn = 0, dNewIn = 0, dOut = 0; // dOut: newCom->edgesOut gains it, oldCom->edgesOut loses it
    for(int i = 0, deg = G->degree[node]; i < deg; ++i){
	int neighbor = nbr[i];
	int live = (neighbor != node) & !visited[neighbor]; // self loops and already-moved nodes count for nothing
	int w = live & marked[neighbor];                      // will be moved with us: internal to newCom afterwards
	int rest = live & !marked[neighbor];
	int c = wc[neighbor];
	int isOld = rest & (c == oc), isNew = rest & (c == nc);
	dOldIn -= w + isOld; old += isOld;
	dNewIn += w + isNew; new += isNew;
	dOut += rest & !isOld & !isNew;
    }
    oldCom->edgesIn += dOldIn;
    newCom->edgesIn += dNewIn;
    oldCom->edgesOut -= dOut;
    newCom->edgesOut += dOut;
#else
    for(int i = 0; i < G->degree[node]; ++i){
	int neighbor = G->neighbor[node][i];
#if DEBUG
    printf("%d ", neighbor);
#endif
    if(neighbor == node){
	// Self loops
	// This works but I'm not entirely sure why
	continue;
    }
    if(!P->visited[neighbor]){
	if(P->marked[neighbor]){
	#if DEBUG	
	    printf("W ");
	#endif
	    --oldCom->edgesIn;
	    ++newCom->edgesIn;
	}
	else if(P->whichCommunity[neighbor] == oldCom->id){
	#if DEBUG
	    printf("O ");
	#endif
	    --oldCom->edgesIn;
	    ++old;
	}
	else if(P->whichCommunity[neighbor] == newCom->id){
	#if DEBUG
	    printf("N ");
	#endif
	    ++newCom->edgesIn;
	    ++new;
	}
	else{
	#if DEBUG
	    printf("- ");
	#endif
	    ++newCom->edgesOut;
	    --oldCom->edgesOut;
	}
    }
#if DEBUG
    else
	printf("visited");
#endif
    }
#endif // DEBUG
    int diff = old - new;
    oldCom->edgesOut += diff;
    newCom->edgesOut += diff;
    P->visited[node] = 1;

#if VERBOSE > 2
    printf("old = %d, new = %d, diff = %d\n", old, new, old-new);
    printf("AFTER\noc size = %d, nc size = %d\noc in %d, oc out %d, nc in %d, nc out %d\n", oldCom->n, newCom->n, oldCom->edgesIn, oldCom->edgesOut, newCom->edgesIn, newCom->edgesOut);
#endif
}


int NodeInDegree(PARTITION *P, COMMUNITY *C, int node){
    int i, inDeg = 0;
        //printf("START: NodeInDegree for %d in Com %d\n", node, P->whichCommunity[node]);
    for(i=0;i<C->G->degree[node];i++){
	int neigh = C->G->neighbor[node][i];

	//printf("Neighbor %d in com %d\n",neigh, P->whichCommunity[neigh]);
	int belongsTo = P->whichCommunity[neigh]; 
	if(belongsTo == C->id){
	    ++inDeg;
	}
    }

    //printf("END: Node %d in Com %d inDeg %d\n", node, P->whichCommunity[node], inDeg);

    return inDeg;
}

// Counts edges with both ends in C by walking each member's neighbor list: O(sum of degrees) rather than the
// O(C->n^2) GraphAreConnected calls of checking every pair. Relies on whichCommunity agreeing with C->nodeSet,
// which holds everywhere this is called (nodes only change community in MaybeAcceptPerturb, which updates both).
// Self loops are skipped, as in the pairwise version; every other internal edge is seen from both ends.
int CommunityEdgeCount(PARTITION *P, COMMUNITY *C) {
    GRAPH *G = C->G;
    int ends=0;
    for(int i=0; i<C->n; i++) {
	int u = C->nodeSet[i];
	assert(u < G->n && P->whichCommunity[u] == C->id);
	for(int j=0; j<G->degree[u]; j++) {
	    int v = G->neighbor[u][j];
	    if(v != u && P->whichCommunity[v] == C->id) ++ends;
	}
    }
    assert(ends % 2 == 0);
    //printf("Com %d size %d, In %d\n", C->id, C->n, ends/2);
    return ends/2;
}

int CommunityEdgeOutwards(PARTITION * P, COMMUNITY *C){
    int out = 0;
    for(int i = 0; i < C->n; ++i){
	int u = C->nodeSet[i];
	int degree = C->G->degree[u];
	int inDeg = NodeInDegree(P, C, u);
	out += degree - inDeg;

	
    }

    return out;
}

// Returns an empty partition containing no communities (they're not even allocated)
PARTITION *PartitionAlloc(GRAPH *G) {
    PARTITION *P = Calloc(sizeof(PARTITION), 1);
    P->G=G;
    P->C = Calloc(sizeof(COMMUNITY**), G->n);
    P->whichCommunity = Calloc(sizeof(int), G->n);
    P->whichMember = Calloc(sizeof(int), G->n);
    //  P->common = SetAlloc(G->n);
    P->visited = Calloc(sizeof(unsigned char), G->n); // A set for community update to avoid double counting
    P->marked = Calloc(sizeof(unsigned char), G->n); // Marking which ones will be moved (Essentially SET * toMove but in int * format)
    P->toMove = Calloc(sizeof(int), G->n);    
    P->numMoved = 0; 
    P->iters = 0;
    P->clk = clock();
    return P;  
}

PARTITION *PartitionAddCommunity(PARTITION *P, COMMUNITY *C) {
#if VERBOSE > 2 
    printf("Add com %d, Before update, P->n = %d\n", C->id, P->n);
#endif
    assert(P->n < P->G->n);
    int i = P->n;
    if(!P->C[i]) {
        P->C[i] = C;
        P->n++;
        int index = 0;
        for(int j = 0; j < C->n; ++j){
            int u = C->nodeSet[j];
            P->whichCommunity[u] = i;
            P->whichMember[u] = index;
            ++index;
        }
        return P;// find empty community slot
    }
    else{
        printf("MEM ERROR: Attempting to write to an existing community???\n");
        exit(1);
    } 
    return NULL;
}


PARTITION *PartitionDelCommunity(PARTITION *P, int c){
    COMMUNITY * C = P->C[c];
#if VERBOSE > 2 
    printf("Deleting com %d size %d, P->n = %d\n", c, P->C[c]->n, P->n);
    printf("C = %p\n", C);
#endif
    if(C){
        P->total -= C->score;
        P->n--;
        // if C is not the last community, write over the deleted community's info
        
        if(c != P->n){
            int index = 0;
            COMMUNITY * lastCom = P->C[P->n];
            for(int i = 0; i < lastCom->n; i++){
                P->whichCommunity[lastCom->nodeSet[i]] = c;
                P->whichMember[lastCom->nodeSet[i]] = index;
                ++index;
            }
            CommunityFree(C);
            P->C[c] = P->C[P->n];
            P->C[c]->edgesIn = lastCom->edgesIn;
            P->C[c]->edgesOut = lastCom->edgesOut;
            P->C[c]->id = c;
        }
        else
            CommunityFree(C);
#if DEBUG
        printf("Freed Community %d\n", c);
#endif
        P->C[P->n] = NULL;
    }


    return P;
}

void PartitionFree(PARTITION *P) {
    int i;
    for(i=0; i<P->n; i++) if(P->C[i]) {CommunityFree(P->C[i]);}
	Free(P->C);
	Free(P->whichCommunity);
	Free(P->whichMember);
	Free(P->visited);
	Free(P->marked);
	Free(P->toMove);
	Free(P); 
}
// oldCom is where to move the nodes back in case of reject
// newCom is where to get the nodes from
// moveDel is if MoveRandomNode deletes a community if it moves a node where it is the only node in the community
// oldComN and newComN are values of n before a move is considered
// oldComIn, oldComOut, newComIn, newComOut are the respective values before a move is considered
// oldScore and newScore serve the same purpose
// oldDiff and newDiff record the change in scores of the communities if the hypothetical move is done
// For a swap, oldCom is the community of the first node picked and newCom is the community of the second;
// each node goes to the other's community, so neither community changes size (and none is ever deleted)
// _moveOption is 0 = move, MOVE_OPTION_SWAP = swap, MOVE_OPTION_PAIR = a pair of nodes moved to an existing community,
// MOVE_OPTION_CREATE = a pair of nodes moved into the spare community, creating a new one (the last two: see MovePair)
#define MOVE_OPTION_SWAP 3
#define MOVE_OPTION_PAIR 4
#define MOVE_OPTION_CREATE 5
#define MAX_SWAP_TRIES 1000 // attempts at finding two nodes in different communities before giving up on a swap
int _moveOption = -1, _oldCom = -1, _newCom = -1, _moveDel = 0, _oldComN, _newComN, _oldComIn, _oldComOut, _newComIn, _newComOut;
double _oldScore, _newScore, _oldDiff = 0, _newDiff = 0;

// THESE MOVE OPTIONS ASSUME NO OVERLAPPING COMMUNITIES

static void SaveCommunityInfo(COMMUNITY * oldCom, COMMUNITY * newCom){
    _oldComN = oldCom->n; 
    _newComN = newCom->n;
    _newComIn = newCom->edgesIn;
    _newComOut = newCom->edgesOut;
    _oldComIn = oldCom->edgesIn; 
    _oldComOut = oldCom->edgesOut;
    _oldScore = oldCom->score;
    _newScore = newCom->score;
#if DEBUG
    printf("SAVE. Set_oldComN %d, _newComN %d\n", _oldComN, _newComN);
#endif
}

// Choose one random node from any community, move it to a new community
// With noSingletons, never take a node from a community of 2, which would leave a community of 1; returns 0, having
// changed nothing, if it can't find a node to move. Without it, it draws the same random numbers as it always has.
static int MoveRandomNode(PARTITION *P, Boolean noSingletons){
    int u, tries = 0;
    do
	u = P->G->n * Drand48();
    while(noSingletons && P->C[P->whichCommunity[u]]->n == 2 && ++tries < MAX_SWAP_TRIES);
    if(noSingletons && P->C[P->whichCommunity[u]]->n == 2) return 0;
    int oldCom = P->whichCommunity[u];
    COMMUNITY * oc = P->C[oldCom]; 
    _oldCom = oldCom;
    int newCom;
    // Note: MoveRandomNode is not called if there is only 1 community (MovePair is called instead)
    // This function assumes this and does not check
    do{newCom = (int)(P->n * Drand48());} 
    while(newCom == P->whichCommunity[u]); 
    COMMUNITY * nc = P->C[newCom];
    P->marked[u] = 1;
    P->toMove[P->numMoved++] = u;
    SaveCommunityInfo(oc, nc);    
    MoveOneNode(P, u, newCom);    
#if VERBOSE > 1
    printf("Mv(%d,%d->%d) ", u, oldCom, newCom);
#endif
    _newCom = newCom;

    if(oc->n - 1 == 0){
	// In case oc only had 1 node and we moved it away, delete oc
	_moveDel = 1;
    }
#if VERBOSE > 2
    printf("o %d, n %d, P->n %d\n", _oldCom, _newCom, P->n);
#endif
    assert(P->numMoved == 1);
    return 1;
}

// Swap counterpart of MoveOneNode: update edgesIn/edgesOut of u's community A and v's community B
// as if u and v traded places (u goes to B, v goes to A). Like MoveOneNode, this only touches the
// edge counts; nodeSet/whichCommunity/whichMember are only changed in MaybeAcceptPerturb on accept.
// MoveOneNode can't just be called twice: the check at its top compares the stored counts with counts
// recomputed from nodeSet, and the first call has already changed the stored ones. Its "marked"
// shortcut also assumes all marked nodes go to the same community, but u and v go opposite ways.
//
// Let a_x and b_x be the number of neighbors x has in A and in B, not counting u, v or self loops. Then
//   edgesIn:  A += a_v - a_u,  B += b_u - b_v
// and since edgesOut = (sum of degrees) - 2*edgesIn, with degrees not counting self loops,
//   edgesOut: A += deg(v) - deg(u) + 2*(a_u - a_v),  B += deg(u) - deg(v) + 2*(b_v - b_u)
// An edge between u and v crosses between A and B both before and after, so it changes nothing.
static void SwapTwoNodes(PARTITION *P, int u, int v){
    GRAPH *G = P->G;
    COMMUNITY *A = P->C[P->whichCommunity[u]], *B = P->C[P->whichCommunity[v]];
    int a_u = 0, b_u = 0, a_v = 0, b_v = 0, degU = 0, degV = 0;
    // Branch-free counting, as in MoveOneNode: each neighbor adds 0 or 1 to each count rather than taking
    // hard-to-predict branches on its (effectively random) community.
    const int idA = A->id, idB = B->id, *wc = P->whichCommunity;
    const unsigned *nbrU = G->neighbor[u], *nbrV = G->neighbor[v];
    for(int i = 0, deg = G->degree[u]; i < deg; ++i){
	int w = nbrU[i];
	int notSelf = (w != u);        // self loop counts for nothing
	int counted = notSelf & (w != v); // the u--v edge, see above
	int c = wc[w];
	degU += notSelf;
	a_u += counted & (c == idA);
	b_u += counted & (c == idB);
    }
    for(int i = 0, deg = G->degree[v]; i < deg; ++i){
	int w = nbrV[i];
	int notSelf = (w != v);        // self loop counts for nothing
	int counted = notSelf & (w != u); // the u--v edge, see above
	int c = wc[w];
	degV += notSelf;
	a_v += counted & (c == idA);
	b_v += counted & (c == idB);
    }
    A->edgesIn += a_v - a_u;
    B->edgesIn += b_u - b_v;
    A->edgesOut += degV - degU + 2*(a_u - a_v);
    B->edgesOut += degU - degV + 2*(b_v - b_u);
}

// Choose two random nodes that are in different communities and swap their communities
// Returns 0, having changed nothing, if it can't find such a pair, so the caller can do something else
// Note: Like MoveRandomNode, this assumes there is more than 1 community
static int SwapRandomNodes(PARTITION *P){
    int u, v, tries = 0;
    do{
	if(tries++ >= MAX_SWAP_TRIES)
	    return 0;
	u = P->G->n * Drand48();
	v = P->G->n * Drand48();
    }
    while(P->whichCommunity[u] == P->whichCommunity[v]);
    COMMUNITY * oc = P->C[P->whichCommunity[u]];
    COMMUNITY * nc = P->C[P->whichCommunity[v]];
    _oldCom = oc->id;
    _newCom = nc->id;
    P->toMove[P->numMoved++] = u;
    P->toMove[P->numMoved++] = v;
    SaveCommunityInfo(oc, nc);
    SwapTwoNodes(P, u, v);
#if VERBOSE > 1
    printf("Sw(%d,%d: %d<->%d) ", u, v, _oldCom, _newCom);
#endif
    assert(P->numMoved == 2);
    return 1;
}

// The spare community: always allocated and empty, so creating a community costs nothing up front (CommunityAlloc
// zeroes a G->n-entry nodeSet, which would cost O(G->n) on every proposal). It is in the partition, as its last
// community P->C[P->n-1], only while a pair move into it is being scored: if the move is accepted it stays there as
// a real community and a new spare is allocated; if rejected it's taken back out, still empty.
static COMMUNITY *_spare;

// A uniformly random neighbor of u that is in u's community, or -1 if u has none. Two passes (count them, then find
// the chosen one) so it takes one random number, not one per candidate as reservoir sampling would.
static int RandomNeighborInCommunity(PARTITION *P, int u){
    const int c = P->whichCommunity[u], deg = P->G->degree[u], *wc = P->whichCommunity;
    const unsigned *nbr = P->G->neighbor[u];
    int count = 0;
    for(int i = 0; i < deg; i++) count += (nbr[i] != (unsigned)u) & (wc[nbr[i]] == c); // branch-free, as in MoveOneNode
    if(count == 0) return -1;
    int pick = count * Drand48();
    for(int i = 0; i < deg; i++)
	if(nbr[i] != (unsigned)u && wc[nbr[i]] == c && pick-- == 0) return nbr[i];
    return -1; // not reached
}

// For -m all: move a random node u together with a random neighbor v from its own community A, either
//  - into the spare community, creating a new community of 2 (MOVE_OPTION_CREATE), or
//  - into another random community (MOVE_OPTION_PAIR); if u and v were all of A, A is emptied and deleted on accept.
// Moving two at a time is what lets communities be created and deleted without ever leaving one with exactly 1
// member. Costs about deg(u)+deg(v), like a move or a swap, unlike the merge and split this mode used to have.
// Returns 0, having changed nothing, if that's not allowed for this u: u has no neighbor in A, A has 3 members (it
// would be left with 1), or A has 2 and the destination is the spare (that would just rename A).
static int MovePair(PARTITION *P){
    int u = P->G->n * Drand48();
    int a = P->whichCommunity[u];
    COMMUNITY *oc = P->C[a];
    Boolean create = (P->n == 1 || Drand48() < 0.5);
    if(oc->n == 3 || (create && oc->n == 2)) return 0;
    int v = RandomNeighborInCommunity(P, u);
    // A community of 2 can always move out as a pair, even if they aren't neighbors: it couldn't be deleted otherwise,
    // since moving out just one of them would leave a community of 1
    if(v < 0 && oc->n == 2) v = oc->nodeSet[oc->nodeSet[0] == u ? 1 : 0];
    if(v < 0) return 0;

    int dest;
    if(create){
	if(!_spare) _spare = CommunityAlloc(P->G, 0);
	_spare->id = P->n; // PartitionAddCommunity puts it in slot P->n, but doesn't set its id
	PartitionAddCommunity(P, _spare);
	dest = P->n - 1;
	_moveOption = MOVE_OPTION_CREATE;
    }
    else{
	do dest = (int)(P->n * Drand48()); while(dest == a);
	_moveOption = MOVE_OPTION_PAIR;
    }
    COMMUNITY *nc = P->C[dest];
#if VERBOSE > 1
    printf("Pr(%d,%d: %d->%d%s) ", u, v, a, dest, create ? " new" : "");
#endif
    P->marked[u] = P->marked[v] = 1;
    P->toMove[P->numMoved++] = u;
    P->toMove[P->numMoved++] = v;
    SaveCommunityInfo(oc, nc);
    MoveOneNode(P, u, dest);
    MoveOneNode(P, v, dest);
    _oldCom = a;
    _newCom = dest;
    if(oc->n == 2) _moveDel = 1; // A is emptied: delete it on accept
    return 1;
}

double ScorePartition(Boolean global, foint f){

    PARTITION *P = (PARTITION*) f.v;
#if VERBOSE > 0
    printf("SCORING PARTITION o = %d, n = %d, P->n = %d, P->numMoved = %d\n", _oldCom, _newCom, P->n, P->numMoved);
	printf("ncn %d, ocn %d\n", _newComN, _oldComN);
#endif
	if(_oldCom == -1 && _newCom == -1){
#if VERBOSE > 0
	    printf("No moves have been made yet\n");	    
#endif
	}
	else{
	    // A swap sends one node each way, so neither community changes size
	    int sizeChange = (_moveOption == MOVE_OPTION_SWAP) ? 0 : P->numMoved;
	    // In case of a split/merge reject P->C[n] will no longer exist
	    if(_newCom == P->n){
		int swap = _newCom;
		_newCom = _oldCom;
		_oldCom = swap;
	    }
	    if(_oldCom != P->n){
		// In case oldCom exists, record the change for oldCom
		// If it doesn't exist, the only changes of the score will be reflected in newCom
		COMMUNITY * old = P->C[_oldCom];
		double oldBefore = old->score;
		int testN = _oldComN - sizeChange;
		// A community this perturbation empties (moving out its last node, or its last pair) is deleted on accept,
		// so it contributes 0. Don't ask the score function about an empty community: Conductance and
		// NormalizedCut return 99999 for one (Expansion 9999999), which would make such a move look terrible.
		double oldScore = testN > 0 ? pCommunityScore(P, old, testN) : 0;
		_oldDiff = oldScore - oldBefore;
		P->total += _oldDiff;
#if VERBOSE > 1
		printf("os = %g, ob = %g change = %g \n", oldScore, oldBefore, _oldDiff);
#endif 

	    }
	    COMMUNITY * new = P->C[_newCom];
	    double newBefore = new->score;
	    int testN = _newComN + sizeChange;
	    double newScore = pCommunityScore(P, new, testN);
	    _newDiff = newScore - newBefore;
	    P->total += _newDiff;
#if VERBOSE > 1
	    printf("ns = %g, nb = %g change = %g \n", newScore, newBefore, _newDiff);
#endif 
	}
#if VERBOSE > 0
	printf("Updated total = %g\n\n", P->total);
#endif
	
	return P->total;
    }

// returns the CHANGE in score due to the move
double PerturbPartition(foint f) {
    PARTITION *P = (PARTITION *) f.v;
    double before = P->total; 
    P->numMoved = 0;    

#if PRINT_ITERS
    {
    static unsigned long iter;
    // clock() is a system call, so only read it on iterations that actually print
    int itersSoFar = P->iters++;
    if(iter++ % 1000==0) {
	double elapsed = (double)(clock() - P->clk) / CLOCKS_PER_SEC;
	printf("\r%-0f\t", itersSoFar / elapsed);
    }
    }
#endif
    
#if DEBUG
    printf("Before perturb\n");
    int fail = 1;
    for(int i = 0; i < P->n; ++i){ 
    	COMMUNITY * temp = P->C[i];
	printf("Com %d, has %d nodes, score %g, in %d, out %d\n", i, temp->n, temp->score, temp->edgesIn, temp->edgesOut);
	PrintCommunity(temp);
	if(temp->edgesIn < 0 || temp->edgesOut < 0){
	    printf("ERROR: Negative edges detected!\n");
	    fail = 0;
 	}
    }
    printf("P->total score = %g\n", P->total);
    for(int i = 0; i < P->G->n; ++i){
	// Below line will print out a lot of garbage, only use for extreme debugging
	//printf("Node %d in Com %d, index %d\n", i, P->whichCommunity[i], P->whichMember[i]);
	if(P->C[P->whichCommunity[i]]->nodeSet[P->whichMember[i]] != i){
	    printf("ERROR: Mem mismatch. Node %d, Com %d, index %d\n", i, P->whichCommunity[i], P->whichMember[i]);
	    fail = 0;
	}	
	if(P->C[P->whichCommunity[i]]->id != P->whichCommunity[i]){
	    printf("ERROR: Com mismatch. Node %d, Com %d index %d\n", i, P->whichCommunity[i], P->whichMember[i]);
	    fail = 0;
	}
    }
    
    if(!fail){
	exit(1);
    }

    int comNums = 1;
    for(int i = 0; i < P->G->n; ++i){	    
	if(P->whichCommunity[i] >= P->n){
	    comNums = 0;
	    printf("ERROR: Node %d is in Com %d > %d\n", i, P->whichCommunity[i], P->n);
	}	    
    }
    assert(comNums);
#endif

    // move and swap draw exactly the random numbers they did as a compile-time PERTURB_MODE, so seeded runs are unchanged
    int done = 0;
    if(_perturbMode == PERTURB_ALL){
	// move (never leaving a community of 1), swap, or move a pair of neighbors (creating or deleting a community),
	// one third each; if the one chosen isn't possible right now, try the others
	int first = Drand48() * 3;
	for(int k = 0; k < 3 && !done; k++){
	    int op = (first + k) % 3;
	    if(op == 0 && P->n > 1 && MoveRandomNode(P, true)) { _moveOption = 0; done = 1; }
	    else if(op == 1 && P->n > 1 && SwapRandomNodes(P)) { _moveOption = MOVE_OPTION_SWAP; done = 1; }
	    else if(op == 2) // MovePair sets _moveOption itself
		for(int tries = 0; !done && tries < MAX_SWAP_TRIES; tries++) done = MovePair(P);
	}
    }
    else if(P->n > 1){
	int choice = (_perturbMode == MOVE_ONLY) ? 0 : ((Drand48() < 0.5) ? 0 : MOVE_OPTION_SWAP); // move or swap, 50/50
	if(choice == MOVE_OPTION_SWAP && SwapRandomNodes(P)) _moveOption = MOVE_OPTION_SWAP;
	else { MoveRandomNode(P, false); _moveOption = 0; } // a move, or a swap wasn't possible
	done = 1;
    }
    else // everything is in one community, so move and swap have nowhere to go: create a new community
	for(int tries = 0; !done && tries < MAX_SWAP_TRIES; tries++) done = MovePair(P);
    if(!done) Fatal("PerturbPartition: couldn't find any perturbation to make (does the graph have edges?)");
    double after = ScorePartition(true, f);
#if VERBOSE > 0    
    printf("Before = %f, After = %f\n", before, after); 
#endif   
    // Only nodes in toMove are ever visited or marked, so clear just those rather than all G->n flags
    for(int i = 0; i < P->numMoved; ++i)
	P->visited[P->toMove[i]] = P->marked[P->toMove[i]] = 0;


    return after-before;
}

Boolean MaybeAcceptPerturb(Boolean accept, foint f) {
#if VERBOSE > 0    
    printf("Accept? %d\n", accept);
#endif

    PARTITION * P = (PARTITION *) f.v;
        
    COMMUNITY * newCom = NULL;
    COMMUNITY * oldCom = NULL;

    if(P->C[_newCom])
	newCom = P->C[_newCom];
    if(P->C[_oldCom])
	oldCom = P->C[_oldCom];
     
#if DEBUG
    
    printf("P->n = %d ", P->n); 
    if(newCom)
	printf("_newCom = %d size %d ", newCom->id, newCom->n);
    else
	printf("newCom DNE ");
    if(oldCom)
	printf("_oldCom = %d size %d ", oldCom->id, oldCom->n);
    else
	printf("oldCom DNE ");
    printf("numMoved = %d\n", P->numMoved);
    for(int i = 0; i < P->n; ++i){
	COMMUNITY * temp = P->C[i];
	printf("Com %d has %d nodes, %d in, %d out, score %g\n", i, temp->n, temp->edgesIn, temp->edgesOut, temp->score);
    }
    
    
    printf("_newComN %d, _oldComN %d, oc->in %d, oc->out %d, nc->in %d, nc->out %d\n", _newComN, _oldComN, _oldComIn, _oldComOut, _newComIn, _newComOut);

#endif
    
    if(accept){ 
	// Actually move the nodes if its accepted
    	oldCom->score += _oldDiff;
	newCom->score += _newDiff;
		
	if(_moveOption == MOVE_OPTION_SWAP){
	    // Neither community changes size, so just exchange the two nodes' places
	    int u = P->toMove[0], v = P->toMove[1];
	    int iu = P->whichMember[u], iv = P->whichMember[v];
	    oldCom->nodeSet[iu] = v;
	    newCom->nodeSet[iv] = u;
	    P->whichMember[u] = iv;
	    P->whichMember[v] = iu;
	    P->whichCommunity[u] = newCom->id;
	    P->whichCommunity[v] = oldCom->id;
	}
	else{
	    for(int i = 0; i < P->numMoved; ++i){
		CommunityDelNode(oldCom, P, P->toMove[i]);
		CommunityAddNode(newCom, P, P->toMove[i]);
	    }
	}

	// The spare community is now a real one (it already sits in the partition): allocate a new spare next time
	if(_moveOption == MOVE_OPTION_CREATE)
	    _spare = NULL;
	// If we moved everything out of a community (one node, or a pair), delete it
	if(_moveDel){
	    PartitionDelCommunity(P, _oldCom);
	    oldCom = NULL;
	}
	
    }
    else {


	// In the case of reject, update the information to the old information
#if DEBUG
	printf("REJECTION\n");
	printf("Before P->total %g, Score old %g, new %g\n", P->total, oldCom->score, newCom->score);	
#endif	
	oldCom->edgesIn = _oldComIn;
	oldCom->edgesOut = _oldComOut;
	newCom->edgesIn = _newComIn;
	newCom->edgesOut = _newComOut;
	oldCom->score = _oldScore;
	newCom->score = _newScore; 
	P->total -= _oldDiff;
	P->total -= _newDiff;
#if DEBUG
	printf("After P->total %g, Score old %g, new %g\n", P->total, oldCom->score, newCom->score);
#endif
	if(_moveOption == MOVE_OPTION_CREATE){
	    // Take the spare back out of the partition, unfreed: nobody was added to it, and its counts and score
	    // were just restored to 0, so it's ready for the next creation
	    assert(newCom == _spare && newCom->n == 0 && _newCom == P->n - 1 && newCom->score == 0);
	    P->C[--P->n] = NULL;
	    newCom = NULL;
	}
    }
    
    if(oldCom)
	_oldComN = oldCom->n;
    else
	_oldComN = 0;
    if(newCom)
	_newComN = newCom->n;
    else
	_newComN = 0;	
#if DEBUG
    printf("Now holding true values, _oldComN %d, _newComN %d\n", _oldComN, _newComN);
#endif
    _oldCom = -1; // This ensures that I don't score the partition with the wrong information
    _newCom = -1; // The score is properly updated on MaybeAccept

    
    P->numMoved = 0;
#if DEBUG
    printf("After A/R\n");
    for(int i = 0; i < P->n; ++i){ 
    	COMMUNITY * temp = P->C[i];
	printf("Com %d, has %d nodes, score %g, in %d, out %d\n", i, temp->n, temp->score, temp->edgesIn, temp->edgesOut);
	PrintCommunity(temp);
    }
    
    //For extreme debugging
    /*for(int i = 0; i < P->G->n; ++i){
    	printf("Node %d in Com %d, index %d\n", i, P->whichCommunity[i], P->whichMember[i]);
    }*/

    int fail = 1; 
    for(int i = 0; i < P->n; ++i){
	COMMUNITY * C = P->C[i];
	assert(C->n > 0);
	int groundOut = CommunityEdgeOutwards(P, C);
	int groundIn = CommunityEdgeCount(P, C);  
	if(groundOut != C->edgesOut){
	    printf("ERROR: Com %d GroundOut %d != stored %d\n", i, groundOut, C->edgesOut);
	    fail = 0;
	}
	if(groundIn != C->edgesIn){
	    printf("ERROR: Com %d GroundIn %d != stored %d\n", i, groundIn, C->edgesIn);
	    fail = 0;
	}
    }
    assert(fail);
#endif

    _moveDel = 0;
#if VERBOSE > 0   
    printf("Current total = %f\n\n", P->total);
#endif
#if DEBUG
    SAR(0, f);
#endif
    return accept;
}

void HillClimbing(PARTITION *P, int tries){
    int i;
    foint f;
    f.v = (void*)P;

    printf("Beginning score %g\n", P->total);
    for(i = 0; i < tries; i++) {
	//for(int l = 0; l < P->n; l++) printf("%d, %p, size = %d\n", l, P->C[l], P->C[l]->n);
	double delta = PerturbPartition(f);
	printf("delta = %g...", delta);

	if(delta > 0) {
	    printf("accept\n");
	    MaybeAcceptPerturb(true, f);
	}
	else{
	    printf("reject\n");
	    MaybeAcceptPerturb(false, f);
	}
    }
    printf("Final score %g\n", P->total);
}

// Short for Simmulated Annealing Report
// Called every 1% to report best community
// Also makes sure each of the communities hold correct information
void SAR(int iters, foint f){

    PARTITION * P = f.v;
    int fail = 1, in, out, best_id = -1;
    double ground = 0, stored = 0, best = -999999, totalGround = 0, totalStored = 0;
    for(int i = 0; i < P->n; ++i){
	COMMUNITY * com = P->C[i];
	in = CommunityEdgeCount(P, com);
	out = CommunityEdgeOutwards(P, com);
	if(com->score > best){
	    best = com->score;
	    best_id = com->id;
	}
#if VERBOSE > 2 
	Note("\nCom %d FROM GROUND, In %d Out %d\n", i, in, out);
#endif
	if(in != com->edgesIn){
	    fail = 0;
	    Note("Com %d edgesIn ERROR: ground %d vs stored %d\n", i, in, com->edgesIn);
	}
	if(out != com->edgesOut){
	    fail = 0;
	    Note("Com %d edgesOut ERROR: ground %d vs stored %d\n", i, out, com->edgesOut);
	}
#if 1
	ground = pCommunityScore(P, com, com->n);
	if(fabs(ground - com->score) > 0.001){
	    Note("Com %d ERROR: Ground score %g, stored score %g\n", i, ground, com->score);
	    fail = 0;
	}
	totalStored += com->score;
	totalGround += ground;
#endif
    }
#if 0
    printf("P->Total %g, totalStored %g, totalGround %g\n", P->total, totalStored, totalGround);
#endif
#if 1
    assert(fabs(P->total - totalStored) < 0.001);
    assert(fabs(P->total - totalGround) < 0.001);
    assert(P->total >= 0);

#endif
    assert(fail);
    if(fail == 0){
	printf("fail\n");
	exit(1);
    }
	
    printf("\tP->n = %d Best: Com %d, with n %d, score %g  \tTotal score = %g", P->n, best_id, P->C[best_id]->n, best, P->total);
}

// Assumes the P is already properly allocated
// Directly modifies P
void PartitionRead(FILE * fp, PARTITION * P){
    char *line = NULL;
    size_t cap = 0;
    int numCom = 0;
    SET * overlapCheck = SetAlloc(P->G->n);
    SET * checkAll = SetAlloc(P->G->n);

    while(getline(&line, &cap, fp) != -1){
        line[strcspn(line, "\r\n")] = '\0';

        // skip blank lines so they don't create empty communities
        if(line[0] == '\0') continue;

        COMMUNITY * C = CommunityAlloc(P->G, numCom++);

        char *saveptr = NULL;
        for(char *token = strtok_r(line, " \t", &saveptr);
            token != NULL;
            token = strtok_r(NULL, " \t", &saveptr)){
            // Tokens are node names as they appear in the graph file, the same labels PrintCommunity prints and other
            // tools (eg leidenalg) use. Look up the internal index: it is NOT atoi(token), since internal indices are
            // assigned in order of first appearance in the graph file.
            foint info;
            if(!TreeLookup(P->G->nameDict, (foint)token, &info)){
                printf("ERROR: node %s is not in the graph\n", token);
                exit(1);
            }
            int node = info.i;
            if(SetIn(overlapCheck, node)){
                printf("ERROR: %s node is in an overlapping community\nSorry, haven't implemented that yet\n", token);
                exit(1);
            }
            SetAdd(overlapCheck, node);
            CommunityAddNode(C, P, node);
            SetAdd(checkAll, node);
        }
        PartitionAddCommunity(P, C);
    }
    // Extra community to make sure that all nodes are accounted for
    COMMUNITY * Extra = CommunityAlloc(P->G, numCom++);
    for(int i = 0; i < P->G->n; ++i){
	if(!SetIn(checkAll, i)){
	    printf("WARNING: Node %s is not in any community. Putting it into catch all\n", P->G->name[i]);
	    CommunityAddNode(Extra, P, i);
	}
    }
    if(Extra->n == 0){
	CommunityFree(Extra);	
	printf("All nodes accounted for, deleting catch all community\n");
    }
    else{
	PartitionAddCommunity(P, Extra);
	printf("Catch all community added into partition\n");
    }
    
    if(!pCommunityScore){
	printf("Note: Default objective function is Hayes\n");
    }
    for(int i = 0; i < P->n; ++i){
	COMMUNITY * C = P->C[i];
	C->edgesIn = CommunityEdgeCount(P, C);
	C->edgesOut = CommunityEdgeOutwards(P, C);
	double s = pCommunityScore(P, C, C->n); 
	C->score = s;
	P->total += s;     
    }
    fclose(fp);
}

void PrintAllScores(PARTITION * P){
    double (*ObjectiveFuncs[])(PARTITION * P, COMMUNITY *, int) = {HayesScore, IntraEdgeDensity, InterEdgeDensity, NewmanAndGirvan, Conductance};
    const char * FuncNames[] = {"HayesScore", "IntraEdgeDensity", "InterEdgeDensity", "NewmanAndGirvan", "Conductance"};
    for(int i = 0; i < 5; ++i){
	double score = 0; 
	for(int j = 0; j < P->n; ++j){
	    COMMUNITY * C = P->C[j];
	    score += ObjectiveFuncs[i](P, C, C->n);
	}
	if(i != 3){
	    printf("Average %s, score = %g\n", FuncNames[i] , score / P->n);
	}
	else{
	    printf("%s, score = %g\n", FuncNames[i], score);
	}
    }
}

#define RANDOM_START 0
#define CHECK_OVERLAP 1

// If the user does not provide a Partition, create a new one
static void BuildInitialPartition(PARTITION *P)
{
    GRAPH *G = P->G;
    int i;
#if RANDOM_START
    int numCommunities = 2; // communities numbered 0 through numCommunities-1 inclusive
    printf("Starting with %d random communities\n", numCommunities);
    for(i=0; i<numCommunities; i++) PartitionAddCommunity(P, CommunityAlloc(G, i));

    for(i=0; i<G->n; i++) {
	int which = (int)(Drand48() * numCommunities);
	printf("%d->%d, ", i, which);
	CommunityAddNode(P->C[which], P, i);
    }

#else

    printf("BFS-based communities: \n");
    SET *nodesUsed=SetAlloc(G->n); // cumulative set of nodes that have been put into a partition

    // On the heap: as VLAs these overflow the stack on big graphs
    int *nodeArray = Malloc(sizeof(int) * G->n), *distArray = Malloc(sizeof(int) * G->n), numCom = 0;
    for(i=0; i<G->n; i++) distArray[i] = -1; // as GraphBFSLocal requires; it leaves it this way
    while(SetCardinality(nodesUsed) < G->n) {
	int seed;
	do { seed = (int)(Drand48() * G->n); }
	while(SetIn(nodesUsed, seed));
	int numAdded=0, distance = 4; // should be far enough
	// list of nodes within "distance" of seed. GraphBFSLocal gives the same list as GraphBFS, but GraphBFS resets
	// all G->n entries on every call, which made building the initial partition O(G->n * number of communities)
	int n=GraphBFSLocal(G, seed, distance, nodeArray, distArray);
	//printf("BFS(%d[%d])=%d", seed, G->degree[seed], n);
	assert(n>0 && nodeArray[0]==seed);
	COMMUNITY *C = CommunityAlloc(G, numCom);
	for(i=0; i<n; i++) if(!SetIn(nodesUsed,nodeArray[i]) && Drand48() > 0.5) {
	    SetAdd(nodesUsed,nodeArray[i]); CommunityAddNode(C, P, nodeArray[i]); ++numAdded;
	}
	//printf("%d ", numAdded); fflush(stdout);
	//assert(C->n >0 && C->n < G->n && C->n==numAdded);
	if(C->n > 0){
	    PartitionAddCommunity(P, C);
	    ++numCom;
	}
	else
	    CommunityFree(C);
	//printf("Size of Community = %d\n", C->n);
    }

    Free(nodeArray);
    Free(distArray);
    SetFree(nodesUsed);

#endif
    printf("Starting num coms = %d\n", P->n);

    SET * found = SetAlloc(G->n);
    for(int k = 0; k < P->n; ++k){
	if(P->C[k]->n == 0)
	    printf("ERROR: Com %d has 0 nodes\n", k);
#if CHECK_OVERLAP
	int n = P->C[k]->n;
	for(int l = 0; l < n; ++l){
	    int node = P->C[k]->nodeSet[l];
	    if(SetIn(found, node))
		printf("ERROR: %d is in an overlapping community\n", node);
	    SetAdd(found, node);
	}

#endif
    }
    SetFree(found);

    // Initiate scores for all communities
    for(int i = 0; i < P->n; ++i){
	COMMUNITY * C = P->C[i];
	C->edgesIn = CommunityEdgeCount(P, C);
	C->edgesOut = CommunityEdgeOutwards(P, C);
	double s = pCommunityScore(P, C, C->n);
	//printf("Score = %f, edgesIn %d, edgesOut %d\n", s, C->edgesIn, C->edgesOut);
	C->score = s;
	P->total += s;
    }
}

static void RunAnneal(PARTITION *P, int dir, int parRead)
{
    GRAPH *G = P->G;
#if 0
    HillClimbing(P, 200);
#else
    foint f;
    f.v = P;

    if(_tolerance > 0 && parRead == 0)
	printf("Tolerance = %g (iterations per temperature chosen adaptively)\n", _tolerance);
    else
	printf("Num iters = %lu\n", _iterFactor * G->numEdges);
                                                                                                // Set num iters here
    // unsigned long: _iterFactor*numEdges overflows 32 bits on big graphs (eg 60000 * >71582 edges)
    SIM_ANNEAL *sa = SimAnnealAlloc(dir, f, PerturbPartition, ScorePartition, MaybeAcceptPerturb, _iterFactor*G->numEdges, 0,0,SAR);
    if(parRead == 0){
	// If user didn't provide partition run actual sim anneal
	if(0 && G->n==2390 && G->numEdges==16127) {
	    printf("Hmm, this looks like yeast.el/communities.in, using canned schedule\n");
	    SimAnnealSetSchedule(sa, 3, 8);
	}
	else
	    SimAnnealAutoSchedule(sa); // to automatically create schedule
    }
    else{
	// hill climbing
	// TODO: Test if partition read actually hill climbs
	SimAnnealSetSchedule(sa, 0, 0);
    }
    // only when annealing: the hill-climbing schedule above (T=0) has nothing to settle
    if(_tolerance > 0 && parRead == 0) SimAnnealSetTolerance(sa, _tolerance, 0);

    SimAnnealRun(sa); // returns >0 if success, 0 if not done and can continue, <0 if error
    SimAnnealFree(sa);
#endif
}

static void PrintResults(PARTITION *P)
{
#if 0

    // Prints the biggest community, not really useful

    int nodes = 0, biggest = 0, num, which=-1;
    for(int j = 0; j < P->n; ++j){
	num = P->C[j]->n;
	//int inEdges = CommunityEdgeCount(P, P->C[j]);
	//printf("Com %d has %d nodes, %d edges, with edge density %g\n", j, num, inEdges, inEdges/(num*(num-1)/2.0));
	nodes += num;
	if(HayesScore(P, P->C[j], P->C[j]->n) && num > biggest) {
	    biggest = num;
	    which = j;
	}

    }
    assert(nodes == P->G->n);
    printf("Final score = %f\n", P->total);
    if(which == -1)
	which = 0;
    printf("Biggest community is #%d, with %d nodes:\n", which, biggest);
    PrintCommunity(P->C[which]);
#endif

#if PRINT_ALL_COMMUNITIES
    printf("\n Start ALL COMMUNITIES\n");
    for(int i = 0; i < P->n; ++i){
	PrintCommunity(P->C[i]);
	//printf("\n");
    }
#endif
    printf("Total time elapsed = %.2f seconds\n", (double)(clock() - P->clk)/ CLOCKS_PER_SEC);
#if PRINT_ALL_SCORES
    PrintAllScores(P);
#endif
}

static void CopyStream(FILE *from, FILE *to)
{
    char buf[BUFSIZ];
    size_t n;
    rewind(from);
    while((n = fread(buf, 1, sizeof(buf), from)) > 0)
	fwrite(buf, 1, n, to);
    fflush(to);
}

// Simulated annealing is one long chain of dependent moves, and every run draws from drand48's one global stream,
// so a single run can't be split across threads. Instead, run numRuns
// independent anneals, each in its own forked process with its own seed (seed, seed+1, ...), all from the same
// starting point: the -p partition if one was given, else each builds its own random BFS start. Each run's
// stdout/stderr goes to a temp file; when they're all done, the best run's output is replayed as if it were the
// only run, followed by a one-line summary of every run's final score. Wall time is about that of one run.
typedef struct { double score; int done; } RUN_RESULT;

static void MultiStart(PARTITION *P, int numRuns, unsigned seed, int dir, int parRead)
{
    RUN_RESULT *result = mmap(NULL, sizeof(RUN_RESULT) * numRuns, PROT_READ|PROT_WRITE, MAP_SHARED|MAP_ANONYMOUS, -1, 0);
    if(result == MAP_FAILED) Fatal("MultiStart: mmap failed");
    FILE **out = Calloc(sizeof(FILE*), numRuns), **err = Calloc(sizeof(FILE*), numRuns);
    pid_t *pid = Calloc(sizeof(pid_t), numRuns);

    printf("Running %d independent annealing runs in parallel, seeds %u..%u\n", numRuns, seed, seed + numRuns - 1);
    for(int k = 0; k < numRuns; ++k){
	result[k].done = 0;
	out[k] = tmpfile(); err[k] = tmpfile();
	if(!out[k] || !err[k]) Fatal("MultiStart: can't create temp file for run %d", k);
	fflush(stdout); fflush(stderr); // so the child doesn't inherit (and later repeat) buffered output
	pid[k] = fork();
	if(pid[k] < 0) Fatal("MultiStart: fork failed for run %d", k);
	if(pid[k] == 0){
	    dup2(fileno(out[k]), STDOUT_FILENO);
	    dup2(fileno(err[k]), STDERR_FILENO);
	    printf("Run %d of %d, seed %u\n", k, numRuns, seed + k);
	    srand48(seed + k);
	    P->clk = clock(); // the child's CPU clock starts at 0
	    if(!parRead) BuildInitialPartition(P);
	    RunAnneal(P, dir, parRead);
	    PrintResults(P);
	    fflush(stdout); fflush(stderr);
	    result[k].score = P->total;
	    result[k].done = 1;
	    _exit(0);
	}
    }

    int best = -1;
    for(int k = 0; k < numRuns; ++k){
	int status;
	waitpid(pid[k], &status, 0);
	if(!WIFEXITED(status) || WEXITSTATUS(status) != 0 || !result[k].done){
	    fprintf(stderr, "WARNING: run %d (seed %u) failed; its output follows\n", k, seed + k);
	    CopyStream(out[k], stderr);
	    CopyStream(err[k], stderr);
	    continue;
	}
	if(best < 0 || dir * (result[k].score - result[best].score) > 0)
	    best = k;
    }
    if(best < 0) Fatal("MultiStart: all %d runs failed", numRuns);

    CopyStream(err[best], stderr);
    CopyStream(out[best], stdout);
    printf("Best of %d runs: run %d (seed %u), score %g. All scores:", numRuns, best, seed + best, result[best].score);
    for(int k = 0; k < numRuns; ++k){
	if(result[k].done) printf(" %g", result[k].score);
	else printf(" FAILED");
    }
    printf("\n");

    for(int k = 0; k < numRuns; ++k){ fclose(out[k]); fclose(err[k]); }
    Free(out); Free(err); Free(pid);
    munmap(result, sizeof(RUN_RESULT) * numRuns);
}

int main(int argc, char *argv[])
{
    //num_threads = sysconf(_SC_NPROCESSORS_ONLN);
    printf("Running with PARANOID_ASSERTS=%d, NDEBUG=%d\n", PARANOID_ASSERTS, NDEBUG);

    pCommunityScore = HayesScore;

    Boolean sparse=maybe, supportNames = true;
    FILE *fp = Fopen(argv[1], "r"); // edge list file is given on the command line

    // we don't care about directed here, graph is assumed undirected
    GRAPH *G = GraphReadEdgeList(NULL, fp, false, supportNames, false);
    fclose(fp);

    printf("G has %d nodes, %d edges\n", G->n, G->numEdges);

    PARTITION *P = PartitionAlloc(G);

    int opt, parRead = 0, dir = 1, eval = 0, numRuns = 1, seedGiven = 0;
    unsigned seed = 0;
    while((opt = getopt(argc, argv, "p:s:e:r:t:n:T:m:")) != -1){
	switch(opt){
	    case('n'):
		_iterFactor = atoi(optarg);
		break;
	    case('m'):
		// -m chooses the perturbations: all (move, swap, or move a pair of neighbors, which can create or delete a
		// community), move (move only), or swap (move or swap)
		for(_perturbMode = 0; _perturbMode < 3; _perturbMode++)
		    if(strcmp(optarg, _perturbModeName[_perturbMode]) == 0) break;
		if(_perturbMode == 3) Fatal("-m must be all, move or swap, but is \"%s\"", optarg);
		break;
	    case('T'):
		// -T means anneal with a tolerance instead of a fixed number of iterations
		_tolerance = atof(optarg);
		if(_tolerance < 0) Fatal("-T tolerance must be >= 0, but is %g", _tolerance);
		break;
	    case('p'):
		// -p means user is giving partition to start from
		// start hillclimbing immediately
		printf("Reading partition %s\n", argv[2]);
		PartitionRead(Fopen(optarg, "r"), P);
		parRead = 1;
		break;
	    case('s'):
		// -s means we are specifying a objective/scoring function
		printf("Setting scoring function to %s\n", optarg);
		for(int i = 0; i < numScoreOpts; i++){
		    // Hopefully find a matching scoring function name
		    if(strstr(optarg, scoreOpts[i].name) != NULL){
			pCommunityScore = scoreOpts[i].func;
			dir = scoreOpts[i].optimizingForMax;
			printf("NOTE: Using score %s, optimizing dir = %d\n", scoreOpts[i].name, dir);
			break;
		    }
		}
		if(pCommunityScore == NULL){
		    printf("ERROR: Provided scoring function name: %s does not exist.\n", optarg);
		    exit(1);
		}
		break;
	    case('e'):
		// -e means eval mode
		// Read input file similar to partition read option but eval scores
		PartitionRead(Fopen(optarg, "r"), P);
		eval = 1;
		break;
	    case('r'):
		// -r means use this random seed (so runs can be reproduced) instead of a fancy one
		seed = strtoul(optarg, NULL, 10);
		seedGiven = 1;
		break;
	    case('t'):
		// -t means run this many independent anneals in parallel and keep the best; 0 = one per CPU
		numRuns = atoi(optarg);
		if(numRuns <= 0) numRuns = sysconf(_SC_NPROCESSORS_ONLN);
		break;
	}
    }
    if(pCommunityScore == NULL){
	printf("NOTE: Using default HayesScore\n");
	pCommunityScore = HayesScore;
	dir = 1;
    }
    printf("Using perturbation mode \"%s\" (-m)\n", _perturbModeName[_perturbMode]);
    if(!seedGiven) seed = GetFancySeed(false);
    printf("Random seed %u\n", seed);

    if(numRuns > 1 && !eval){
	MultiStart(P, numRuns, seed, dir, parRead);
    }
    else{
	srand48(seed);
	if(!parRead && !eval) BuildInitialPartition(P);
	if(!eval) RunAnneal(P, dir, parRead);
	PrintResults(P);
    }
    PartitionFree(P);
    GraphFree(G);
    return 0;
}
