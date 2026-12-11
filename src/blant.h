// This software is part of github.com/waynebhayes/BLANT, and is Copyright(C) Wayne B. Hayes 2025, under the GNU LGPL 3.0
// (GNU Lesser General Public License, version 3, 2007), a copy of which is contained at the top of the repo.
#ifndef BLANT_H
#define BLANT_H

#include <stdbool.h>
#include "blant-fundamentals.h" // defining k related constants, including SELF_LOOPS
#include "misc.h"
#include "blant-pthreads.h"
#include "sets.h"
#include "tinygraph.h"
#include "blant-window.h"
#include "graph.h"
#include "Oalloc.h"
// #include "mem-debug.h" // need this if you use ENABLE_MEMORY_TRACKING() at the top of main().

void RandomSeed(long seed);
double RandomUniform(void);

#define USE_INSERTION_SORT 0
#define GEN_SYN_GRAPH 0
#define ReportVal(x,fmt) if(!_quiet) Note("%s = "fmt, #x, x)

#define MAX_POSSIBLE_THREADS 64 // set this to something reasonable on your machine (eg odin.ics.uci.edu has 64 cores)
extern int _numThreads, _maxThreads;
extern unsigned long _numSamples;
extern double _confidence; // for confidence intervals
extern Boolean _earlyAbort;  // Can be set true by anybody anywhere, and they're responsible for producing a warning as to why

extern Boolean _directed; //whether graphs are directed

#define mcmc_d 2 // arbitrary d graphlet size < k for MCMC algorithm. Should always be 2 or k-1

// known number of canonicals for k=0 to 12 inclusive (13 entries), for both undirected and directed cases
//  UNDIRECTED
//canons { 0, 1, 2, 4,   11,   34,   156, 1044, 12346, 274668, 12005168, 1018997864, 165091172592}, // note k=12 needs 38 bits
//   k=    0  1  2  3    4     5      6    7      8      9       10         11          12
//orbits { 0, 1, 3, 6,   20,   90,   544, 5096, 79264, 2208612}, // unknown orbit counts for k>9 undirected
//
// DIRECTED
//canons { 0, 1, 4, 16, 218, 9608,  1540944} // unknown canonical counts for k>6 directed
//   k=    0  1  2  3    4     5       6
//orbits { 0, 1, 0, 40, 815, 46881, 9174824} // unknown orbit counts for k>6 directed
extern unsigned long _known_canonical_count[2][13];
extern unsigned long _known_orbit_count[2][13];

// This ugly code is in preparation for allowing k>8 lookup tables (using associative arrays)
#if (TINY_SET_SIZE == 16 && DYNAMIC_CANON_MAP)
  #ifdef __SIZEOF_INT128__  
    typedef unsigned __int128 Gint_type; // need 120 bits for undirected adjacency matrix for k=16...
    #define GINT_FMT "%llu"
    typedef unsigned __int128 Gordinal_type; // ... and max numCanonicals = 64001015704527557894928 < 2^76... what type is that???
    #define GORDINAL_FMT "%llu"
    #define MAX_BINTREE_K 16
  #elif long_width >= 120
    typedef unsigned long Gint_type, Gordinal_type; //... numCanonicals = 64001015704527557894928 < 2^76
    #define GINT_FMT "%lu"
    #define GORDINAL_FMT "%lu"
    #define MAX_BINTREE_K 16
  #elif long_width >= 55
    typedef unsigned long Gint_type; // for k=11, need 55 bits in undirected adjacency matrix, so 64 bits sufficient...
    #define GINT_FMT "%lu"
    #if int_width >=30
      typedef unsigned Gordinal_type; // ... and max numCanonicals = 1018997864 < 2^30, so 32 bits are sufficient
      #define GORDINAL_FMT "%u"
    #else
      typedef unsigned long Gordinal_type;
      #define GORDINAL_FMT "%lu"
    #endif
    #define MAX_BINTREE_K 11
  #else
    #error "cannot do TINY_SET_SIZE 16 due to no integers being wide enough"
  #endif
#elif TINY_SET_SIZE >= 8
  #if int_width >= 28 && short_width >= 16
    typedef unsigned Gint_type; // at k=8, max lookup index is 2^28, so we need 32 bits...
    #define GINT_FMT "%u"
    #if ALLOW_D6
    typedef unsigned Gordinal_type;
    #define GORDINAL_FMT "%u"
    #else
    typedef unsigned short Gordinal_type; //... and max numCanonicals is 12346 < 2^16, so 16 bits is sufficient (commented out b/c directed graphs require 18 bits)
    #define GORDINAL_FMT "%hu"
    #endif
    #define MAX_BINTREE_K 8
  #else
    #error "cannot do TINY_SET_SIZE 8 due to no integers long enough"
  #endif
#else
    #error "unknown TINY_SET_SIZE"
#endif
#if !DYNAMIC_CANON_MAP
extern Gordinal_type _numCanon, _numConnectedCanon;
extern char *_canonNumEdges;
extern Gint_type *_canonList;
#endif
// Star total used to scale absolute counts. It is T_k by default; with the -S
// fallback it is D_j, the expansion-adjusted total.
extern double _totalStarMotifs;
// -S: when the network has no k-star motifs, fall back to smaller star
// motifs for the absolute-count estimate.
extern Boolean _starFallback;
// Star size j used for the absolute-count estimate (k normally).
extern int _starSize;
// Number of j-stars contained in the k-node graphlet g.
int StarCountInTinyGraph(TINY_GRAPH *g, int k, int j);
void SetBlantDirs(void);
double GetCPUseconds(void);
void Int2TinyGraph(TINY_GRAPH* G, Gint_type Gint);
Gint_type TinyGraph2Int(TINY_GRAPH *g, int numNodes);
// Count NBE or EBE expansion paths for one undirected graphlet.
Gint_type ComputeExpansionAlpha(TINY_GRAPH *g, int k, Boolean edgeBased);
// Count MCMC path alphas for one undirected graphlet.
Gint_type ComputeMCMCAlpha(TINY_GRAPH *g, int k);
#if !DYNAMIC_CANON_MAP
Gordinal_type * mapCanonMap(char* BUF, Gordinal_type *K, int k, Boolean directed);
SET *canonListPopulate(char *BUF, Gint_type *canon_list, int k, char *canon_num_edges, Boolean directed); // returns a SET containing list of connected ordinals
Gint_type orbitListPopulate(char *BUF, Gint_type orbit_list[MAX_CANONICALS][MAX_K],
    Gordinal_type orbit_canon_mapping[MAX_ORBITS], char orbit_canon_node_mapping[MAX_ORBITS], Gordinal_type numCanon, int k, Boolean directed);
void orcaOrbitMappingPopulate(char *BUF, int orca_orbit_mapping[58], int k);
char** convertToEL(char* file); // from convert.cpp
#endif
#define DEFAULT_BLANT_DIR "."
#define DEFAULT_CANON_DIR "canon_maps"
extern const char* _BLANT_DIR, *_CANON_DIR;
#if !DYNAMIC_CANON_MAP
extern double **_graphletDegreeVector;
extern double **_orbitDegreeVector, _absoluteCountMultiplier;

// If you're squeemish then use this one to access the degrees:
// THESE NEED TO BE WHOLLY DEPRECATED TO WORK SAFELY WITH MULTITHREADING.
// UTILIZING THESE ACCESSES THE GLOBAL VARIABLES, NOT THE THREAD LOCAL ACCUMULATOR VALUES
// THUS IF IN THE SAMPLING PROCESS YOU CALL THESE (AS IT DOES IN ProcessNodeGraphletNeighbors, WHICH MUST BE FIXED))
// INACCURATE RESULTS WILL BE RETURNED
#define ODV(node,orbit)          _orbitDegreeVector[orbit][node]
#define GDV(node,graphlet) _graphletDegreeVector[graphlet][node]
#endif
// Enable the code that uses C++ to parse input files?
#define SHAWN_AND_ZICAN 0
extern unsigned int _Bk,_Bkd;
#if !DYNAMIC_CANON_MAP
extern Gint_type _numOrbits, (*_orbitList)[MAX_K], *_alphaList;
#endif
extern char **_nodeNames;
extern Boolean _supportNodeNames;
extern unsigned int _k, _min_edge_count;
extern Gordinal_type *_K, *_Kud; // works because max numCanonicals = 12348 < 2^16, but will need to be > 16 bits for k>8.

extern Gordinal_type L_K_Func(Gint_type Gint);
#if DYNAMIC_CANON_MAP
#define L_K(Gint) L_K_Func(Gint)
#else
#define L_K(Gint) (_K ? _K[Gint] : L_K_Func(Gint))
#endif
extern SET *_connectedCanonicals;

// When in community mode: for each node, and for each orbit it is in, a set of its neigbors when it apppears at that orbit
extern SET ***_communityNeighbors;
extern char _communityMode; // 'g' for graphlet or 'o' for orbit; default ???

// Use POWERS OF 2 so we can combine them.
enum OutputMode {undef=0, indexGraphlets=1, indexGraphletsRNO=2, indexOrbits=4, indexMotifs=8, communityDetection=16,
    indexMotifOrbits=32, predict=64, predict_merge=128, graphletFrequency=256, outputODV=512, outputGDV=1024,
    graphletDistribution=2048 // used in Windowing
};
extern enum OutputMode _outputMode; // note they can be LOGINAL OR'd together; modes can overlap!
#if !DYNAMIC_CANON_MAP
extern int *_outputMapping, *_canonNumStarMotifs;

extern double *_graphletCount;
extern int **_graphletDistributionTable;
extern double *_graphletConcentration;
extern unsigned long *_batchRawCount, _batchRawTotalSamples; // batches for confidence intervals
#endif
enum PrecisionMode {PrecUndef, mean, worst};
enum PrecisionWeights {PrecWtNone, PrecWtRaw, PrecWtLog};

enum CanonicalDisplayMode {undefined, ordinal, decimal, binary, orca, jesse, noncanonical};
extern enum CanonicalDisplayMode _displayMode;
#if !DYNAMIC_CANON_MAP
extern Gordinal_type *_orbitCanonMapping; // Maps orbits to canonical (ordinal value, including disconnected graphlets)
extern char *_orbitCanonNodeMapping; // Maps orbits to canonical nodes
#endif
enum FrequencyDisplayMode {freq_display_mode_undef, freq_display_mode_count, freq_display_mode_concentration, freq_display_mode_estimate_absolute};
extern enum FrequencyDisplayMode _freqDisplayMode;
#if !DYNAMIC_CANON_MAP
extern int _orca_orbit_mapping[58]; // Mapping from orbit indices in orca_ordering to our orbits
extern int *_connectedOrbits;
extern int _numConnectedOrbits;
#endif
extern int _numConnectedComponents;
extern int *_componentSize; // number of nodes in each CC
extern int *_whichComponent; // will be an array of size G->n specifying which CC each node is in.
extern SET **_componentSet;

// from -i "nodes of interest" file, the list of nodes to start all graphlet samples, or the identity mapping if not
extern int *_startNodes, _numStartNodes;
extern SET *_startNodeSet;

extern double *_cumulativeProb;
extern Boolean _child, _weighted, _directed;
extern Boolean _rawCounts;
extern Boolean _skipAlphas;
extern int _quiet; // suppress notes and/or warnings, higher value = more quiet

#define SPARSE true // do not try false at the moment, it's broken

Boolean NodeSetSeenRecently(GRAPH *G, unsigned Varray[], int k);

// keeps track of if the stop mode is specified with number of samples (-n) or precision (-p)
enum StopMode {stopOnSamples, stopOnPrecision};
extern enum StopMode _stopMode;

void* RunBlantInThread(void* arg);

#endif
