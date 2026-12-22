/*************************************************************************
 * pipeline-diam.c - exact diameter of a 3D point set:
 *                   MiniDisk -> MaxDist pipeline.
 *
 * Translated from diameter.py and geom.py (project "Diametre 3D :
 * algorithme pipeline radial", version of 04/11/2026), then reorganised
 * for the memory cache (06-07/11/2026): MiniDisk and MaxDist read the
 * points by consecutive blocks of k in the input order; MaxDist removes its
 * NULL holes by compactions decided on windows of the C search (07/11/2026).
 * Python names are kept where the function has a Python counterpart. The
 * earlier scans (step N/phi, prepermuted copy, blocks in MiniDisk only) are
 * archived in pipeline-diam.stride.c; the variants of 07/11 (fixed recall
 * schedule, LAZY trigger, NOHOLE) in pipeline-diam.compact2.c.
 * Visit order (09/11/2026): by default, chunks of ORDER_B = 1024 consecutive
 * points visited with a step about nf/phi (divisor PIPELINE_PHI, chunk size
 * PIPELINE_ORDER_B), without moving the points;
 * PIPELINE_ORDER=file restores the input order (see visit_order).
 * Terms (10/11/2026): a chunk (ORDER_B points) is the unit of the visit
 * order; a block (k points, block_size) is the unit in which the farthest
 * point is chosen (MiniDisk, C, D); a window (W positions read by the C
 * search) is the unit in which a compaction is decided.
 *
 * 1. MiniDisk: minimum enclosing ball (MEB). If its support has 2 points
 *    and the ball was not enlarged, they are the diameter.
 * 2. Otherwise MaxDist, seeded by the longest pair of the support, with
 *    the MEB centre and squared radius.
 *
 * Distances: _SquareDistance3D of Malandain & Boissonnat (util.c), same
 * operations as geom.CountingMetric.dist. With -D_STATS_ the M&B counter
 * counts them, so "average complexity" is the pipeline D/N (MD + MX).
 * The seed of MaxDist and the returned squared diameter of a 2-point
 * MiniDisk result use plain_dist (not counted), as PlainMetric in Python.
 *
 * Differences with the Python version (decided 05/11/2026):
 *  - blocks instead of the step N/phi (see above), lazy radial test in the
 *    C search, compactions by windows instead of the fixed recall schedule,
 *    stable compaction and resume of the scan at the point where it stopped.
 *  - circum_ball solves its 3x3 system by Gaussian elimination with
 *    partial pivoting, not numpy/LAPACK: centres may differ in the last
 *    bits, so MiniDisk counters may differ slightly from Python; the
 *    diameter does not depend on it.
 *  - no trace, no internal timers (timing is done by the caller).
 *  - with -D_PIPELINE_STATS_, the counters of MiniDiskStats / MaxDistStats
 *    are kept and printed on stderr; never read by the algorithm.
 *
 * Survivor copy (10/11/2026): after the first radial filter of MaxDist, the
 * coordinates of the survivors may be copied, contiguously, into the unused
 * tail of the MaxDist pointer array (PIPELINE_COPY, see SurvivorCopy).
 *
 * Errors are never silent: message on stderr, exit(EXIT_FAILURE).
 */

#ifdef _PIPELINE_TIMES_
#define _POSIX_C_SOURCE 200809L   /* clock_gettime */
#endif
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdint.h>
#ifdef _PIPELINE_TIMES_
#include <time.h>
#endif

#include <pipeline-diam.h>

/* ================================================================ constants */

static const double PRECISION = 1.0 + 1.e-12; /* empirical, tunable: relative tolerance of every
                                                 'outside the ball' test */
static const double ETA = 1.e-6;              /* empirical, tunable: MiniDisk band; a point with
                                                 r2 < d2 <= r2 (1 + ETA) is absorbed (radius
                                                 enlarged, centre kept) */
static const double DELTA = 1.e-10;           /* empirical, tunable: safety margin of the
                                                 elimination tests with square roots and
                                                 subtractions (radial filter, local elimination) */

/* Settings (diameter.Settings); the recall schedule of the Python version is replaced by
   the compactions below */
typedef struct {
  int max_steps;             /* MiniDisk safety bound, relaunch included (error beyond) */
} PipeSettings;

/* Blocks: MiniDisk adds the farthest outside point of a block; MaxDist takes as C the live
   point of a block farthest from O, as D the farthest from C beyond AB; k recomputed on the
   live size after each compaction.
   k: environment variable PIPELINE_K, an integer (fixed k) or R256 (default):
   k = min(16384, (N + 4096) / 256).
   Compaction: stable shift, then rotation so that the scan of MaxDist resumes at the point
   where it stopped (cyclic order kept). */
static const PipeSettings DEFAULT_SETTINGS = { 1000 };

/* MaxDist eliminations (07/11/2026).
   - Lazy radial test: in the C search, a live point read with d2 <= the radial bound of the
     current diameter (same bound as run_filter) is eliminated on the spot, no extra distance.
   - Compactions: the C search counts, over windows of W = max(k, L/COMPACT_F) consecutive
     positions read (L = size at the last compaction), the holes read plus the points
     eliminated by the lazy test. A full window with at least COMPACT_HOLES of them makes a
     compaction due; it runs between two searches: stable shift and rotation as run_filter,
     with the radial test only on the positions not read by the C search since the last
     improvement (the others passed the lazy test with the same bound); then k and W are
     recomputed. Bound (reasoning, not measured): a compaction needs >= W/4 eliminations
     since the previous one, so at most about 4 COMPACT_F ln(L_start / L_end). */
static const long COMPACT_F = 8;              /* empirical, tunable: default windows per tour of the
                                                 array; PIPELINE_COMPACT_F overrides it (10/11/2026) */
static const double COMPACT_HOLES = 0.25;     /* empirical, tunable: default fraction of holes /
                                                 positions read in a window that triggers a
                                                 compaction; PIPELINE_COMPACT_HOLES overrides it
                                                 (10/11/2026) */
typedef struct {
  double holes;              /* COMPACT_HOLES or PIPELINE_COMPACT_HOLES */
  double elim_r2;            /* radial bound of the current diameter (as run_filter) */
  long tested;               /* live points read by the C search since the last improvement */
  long elim;                 /* of which eliminated by the lazy test */
  int recall;                /* set by outside_block: a compaction is due */
  long win_size;             /* W, positions per window */
  long win_read;             /* positions read in the current window */
  long win_holes;            /* of which holes or eliminated by the lazy test */
  int seen_start;            /* first position read by the C search since the last improvement */
  long seen;                 /* positions read since then (>= size: all) */
} LazyState;
/* Counters (MiniDiskStats + MaxDistStats); filled only with _PIPELINE_STATS_,
   never read by the algorithm. */
typedef struct {
  long ndist;               /* counted distances so far */
  long md_dist;             /* MiniDisk distances */
  long d_filter0;           /* distances of the first radial pass */
  long d_recalls;           /* distances of the recalls */
  int md_steps;
  int degenerate;
  int decreasing_radius;
  int absorptions;
  int fallbacks;
  int relaunches;
  int mx_run;               /* 1 if MaxDist ran */
  int mx_steps;
  long elim_c;
  long elim_local;
  long elim_radial;
  long elim_radial_recalls;
  long radial_recalls;
  long local_triggers;
  long local_kept;
  long lazy_tested;         /* points read by the C search under the lazy test */
  long lazy_elim;           /* of which eliminated */
  long null_c;              /* NULL holes read by the C search (outside_block) */
  long null_d;              /* NULL holes read by the D search (track_near_block) */
  long null_f;              /* NULL holes read by the radial recalls (run_filter) */
  long compactions;         /* compactions */
  long copied;              /* survivors whose coordinates were copied (0: no copy) */
  long c_cand;              /* candidates C (d2 > radius) read by the C search */
  long c_cmp;               /* of which chosen as C (the first of its block) */
  double tm[7];             /* -D_PIPELINE_TIMES_: instants (s) at the phase limits, see
                               print_times; never read by the algorithm */
} PipeStats;

#ifdef _PIPELINE_STATS_
#define DIST(a, b) (st->ndist++, _SquareDistance3D( (a), (b) ))
#define STAT(x) (x)
#else
#define DIST(a, b) _SquareDistance3D( (a), (b) )
#define STAT(x) ((void)0)
#endif

/* Phase timers (10/11/2026), only with -D_PIPELINE_TIMES_: TIME_MARK(i) stores the current
   monotonic time in st->tm[i]. 0 start, 1 end of MiniDisk, 2 MaxDist list ready (allocation
   and fill), 3 end of the first radial filter, 4 end of the survivor copy, 5 end of MaxDist,
   6 work arrays freed. Side effect: st->tm only. */
#ifdef _PIPELINE_TIMES_
static double now_s( void )
{
  struct timespec t;
  if ( clock_gettime( CLOCK_MONOTONIC, &t ) != 0 ) {
    fprintf( stderr, "_PipelineDiameterInOneList: clock_gettime failed\n" );
    exit( EXIT_FAILURE );
  }
  return( (double)t.tv_sec + 1.e-9 * (double)t.tv_nsec );
}
#define TIME_MARK(i) ( st->tm[i] = now_s() )
#else
#define TIME_MARK(i) ((void)0)
#endif

typedef struct {
  int pos;
  double d2;
} NearItem;


/* ================================================================ helpers */

static void fatal( const char *msg )
{
  fprintf( stderr, "_PipelineDiameterInOneList: %s\n", msg );
  exit( EXIT_FAILURE );
}

/* PlainMetric.dist: same operations as _SquareDistance3D, never counted. */
static double plain_dist( const double *a, const double *b )
{
  return( (b[0]-a[0])*(b[0]-a[0]) +
          (b[1]-a[1])*(b[1]-a[1]) +
          (b[2]-a[2])*(b[2]-a[2]) );
}

/* Python tuple equality: same coordinates (duplicates of a point are 'in'). */
static int same_point( const double *a, const double *b )
{
  return( a[0] == b[0] && a[1] == b[1] && a[2] == b[2] );
}

static int in_set( const double *p, double **set, int n )
{
  int i;
  for ( i = 0; i < n; i++ )
    if ( same_point( p, set[i] ) ) return( 1 );
  return( 0 );
}

static int is_finite( double x )
{
  return( x == x && x <= DBL_MAX && x >= -DBL_MAX );
}

/* geom.local_eps_squared: eps^2 of the neighbourhood of an eliminated C, -1.0 if eps <= 0.
   theoretical invariant: for |CF| <= eps, |FQ| <= eps + m <= AB for every live Q
   (m = largest distance from C to a live point), so F cannot improve the diameter. */
static double local_eps_squared( double apart, double AB, double m_squared )
{
  double eps = (apart - m_squared) / (2 * AB) - DELTA * AB;
  return( eps > 0.0 ? eps * eps : -1.0 );
}


/* ================================================================ balls */

/* geom.ball: centre = midpoint of AB, squared radius |AO|^2 (counted). */
static double ball( const double *A, const double *B, double *O, PipeStats *st )
{
  int i;
  (void)st;
  for ( i = 0; i < 3; i++ ) O[i] = (A[i] + B[i]) / 2;
  return( DIST( A, O ) );
}

/* Solves M x = b (3x3) by Gaussian elimination with partial pivoting.
   Returns 0 if a pivot is exactly 0 (singular, as LinAlgError in numpy), else 1.
   Mutates M and b. */
static int solve3( double M[3][3], double b[3], double x[3] )
{
  int c, r, p, j;
  double t, f;
  for ( c = 0; c < 3; c++ ) {
    p = c;
    for ( r = c + 1; r < 3; r++ )
      if ( fabs( M[r][c] ) > fabs( M[p][c] ) ) p = r;
    if ( M[p][c] == 0.0 ) return( 0 );
    if ( p != c ) {
      for ( j = 0; j < 3; j++ ) { t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
      t = b[c]; b[c] = b[p]; b[p] = t;
    }
    for ( r = c + 1; r < 3; r++ ) {
      f = M[r][c] / M[c][c];
      for ( j = c; j < 3; j++ ) M[r][j] -= f * M[c][j];
      b[r] -= f * b[c];
    }
  }
  for ( r = 2; r >= 0; r-- ) {
    t = b[r];
    for ( j = r + 1; j < 3; j++ ) t -= M[r][j] * x[j];
    x[r] = t / M[r][r];
  }
  return( 1 );
}

/* geom.circum_ball: circumscribed ball of n = 2, 3 or 4 points, in a frame centred on
   P0 = p[0]: with a_i = P_i - P0 and x = O - P0, 2 a_i . x = |a_i|^2 (i >= 1), plus for
   3 points x . (a_1 x a_2) = 0. Returns 0 (degenerate) if the system is exactly
   singular or x is not finite; else 1, O and *r2 = dist(O, P0) (counted). */
static int circum_ball( double **p, int n, double *O, double *r2, PipeStats *st )
{
  double a[3][3], M[3][3], b[3], x[3];
  int i, k;
  (void)st;
  for ( i = 1; i < n; i++ )
    for ( k = 0; k < 3; k++ ) a[i-1][k] = p[i][k] - p[0][k];
  if ( n == 2 ) {
    for ( k = 0; k < 3; k++ ) x[k] = a[0][k] / 2;
  }
  else {
    for ( i = 0; i < n - 1; i++ ) {
      for ( k = 0; k < 3; k++ ) M[i][k] = 2 * a[i][k];
      b[i] = a[i][0]*a[i][0] + a[i][1]*a[i][1] + a[i][2]*a[i][2];
    }
    if ( n == 3 ) {
      M[2][0] = a[0][1]*a[1][2] - a[0][2]*a[1][1];
      M[2][1] = a[0][2]*a[1][0] - a[0][0]*a[1][2];
      M[2][2] = a[0][0]*a[1][1] - a[0][1]*a[1][0];
      b[2] = 0.0;
    }
    if ( !solve3( M, b, x ) ) return( 0 );
    for ( k = 0; k < 3; k++ )
      if ( !is_finite( x[k] ) ) return( 0 );
  }
  for ( k = 0; k < 3; k++ ) O[k] = p[0][k] + x[k];
  *r2 = DIST( O, p[0] );
  return( 1 );
}


/* ================================================================ MiniDisk */

/* itertools.combinations order: next k-subset of {0..n-1}; 0 when exhausted. */
static int next_combination( int *idx, int k, int n )
{
  int i = k - 1, j;
  while ( i >= 0 && idx[i] == n - k + i ) i--;
  if ( i < 0 ) return( 0 );
  idx[i]++;
  for ( j = i + 1; j < k; j++ ) idx[j] = idx[j-1] + 1;
  return( 1 );
}

/* diameter.find_ball: smallest valid ball supported by 'support_size' points of sub
   (nsub points, the new one last) containing the new point. Valid: every other point of
   sub is inside (PRECISION) or in the ETA band (absorbed: r2 enlarged, centre kept).
   Returns 1 and O, *r2, base[0..*nbase-1], *absorbed; 0 if none. */
static int find_ball( double **sub, int nsub, int support_size, PipeStats *st,
                      double *O, double *r2, double **base, int *nbase, int *absorbed )
{
  int idx[4], k, i, found = 0, valid, nabs;
  double *mini[4];
  double *P = sub[nsub-1];
  double Oc[3], rc, d2, best_r = HUGE_VAL;

  if ( nsub == 2 ) {
    *r2 = ball( sub[0], sub[1], O, st );
    base[0] = sub[0]; base[1] = sub[1];
    *nbase = 2;
    *absorbed = 0;
    return( 1 );
  }
  k = support_size < nsub ? support_size : nsub;
  for ( i = 0; i < k; i++ ) idx[i] = i;
  do {
    for ( i = 0; i < k; i++ ) mini[i] = sub[idx[i]];
    if ( !in_set( P, mini, k ) ) continue;
    if ( support_size > 2 ) {
      if ( !circum_ball( mini, k, Oc, &rc, st ) ) {
        STAT( st->degenerate++ );
        continue;
      }
    }
    else {
      rc = ball( mini[0], mini[1], Oc, st );
    }
    nabs = 0;
    valid = 1;
    for ( i = 0; i < nsub; i++ ) {
      if ( in_set( sub[i], mini, k ) ) continue;
      d2 = DIST( sub[i], Oc );
      if ( d2 <= rc * PRECISION ) continue;
      if ( d2 <= rc * (1 + ETA) ) { rc = d2; nabs++; continue; }
      valid = 0;
      break;
    }
    if ( valid && rc < best_r ) {
      best_r = rc;
      O[0] = Oc[0]; O[1] = Oc[1]; O[2] = Oc[2];
      for ( i = 0; i < k; i++ ) base[i] = mini[i];
      *nbase = k;
      *absorbed = nabs;
      found = 1;
    }
  } while ( next_combination( idx, k, nsub ) );
  if ( found ) *r2 = best_r;
  return( found );
}


/* MiniDisk by blocks (diameter.minimum_ball with a block scan): the scan reads the blocks [b k, (b+1) k) of pts in cycle and, in a block, takes the farthest
   point outside the ball (d2 > r2 PRECISION, not in the support, compared by value).
   - farthest point in the ETA band: absorbed (r2 <- its d2, centre kept); every point of
     the block is then inside, so the block counts as clean;
   - farthest point beyond the band: added to the support; the scan goes on with the next
     block (the rest of this block is checked in a later cycle);
   - no outside point: the block is clean.
   theoretical invariant: the ball is certified after nblocks consecutive clean blocks
   (a full cycle). An absorption does not reset the count: the centre is kept and the
   radius only grows, so B(O, r) is inside B(O, r') and the blocks already checked stay inside.
   Outputs: support sup[0..*nsup-1], O, *r2_out, *steps_out, *enlarged_out, *band_out. Errors (fatal): set->max_steps exceeded.
   Nesting 4 in the block scan (cycle / block / point / farthest): kept flat otherwise. */
/* ================================================================ visit order */

/* Order in which MiniDisk and MaxDist visit the input list (09/11/2026). PIPELINE_ORDER unset
   or "phi" (default; "phi256" is an accepted alias, same order): the nf = floor(size / B)
   full chunks of B consecutive points (B = PIPELINE_ORDER_B, default ORDER_B) are visited
   with the step s = auto_step(nf, PIPELINE_PHI) (default phi),
   in order inside each chunk; the last partial chunk (size mod B points) comes last.
   Chunks are not the blocks of k points of MiniDisk and MaxDist (see block_size).
   "file": input order (the order of the versions up to 08/11/2026).
   No point and no pointer is moved for MiniDisk; MaxDist fills its existing pointer copy in
   this order. */
static const long ORDER_B = 1024;  /* empirical, tunable: default points per chunk of the phi
                                      order (09/11/2026: 1024 better than 256 and 4096 on the
                                      9 real models); PIPELINE_ORDER_B overrides it */

typedef struct {
  long b;                  /* points per chunk */
  long nf;                 /* full chunks */
  long s;                  /* step between visited chunks; 0: input order */
} VisitOrder;

static long gcd_l( long a, long b )
{
  long t;
  if ( a < 0 ) a = -a;
  if ( b < 0 ) b = -b;
  while ( b != 0 ) { t = a % b; a = b; b = t; }
  return( a );
}

static int is_prime_l( long k )
{
  long i;
  if ( k < 2 ) return( 0 );
  if ( k % 2 == 0 ) return( k == 2 );
  for ( i = 3; i * i <= k; i += 2 )
    if ( k % i == 0 ) return( 0 );
  return( 1 );
}

/* diameter.auto_step: first prime >= n / divisor coprime with n (1 if n < 3).
   theoretical invariant: gcd(step, n) = 1, so t -> (t * step) mod n is a permutation. */
static long auto_step_l( long n, double divisor )
{
  long k;
  if ( n < 3 ) return( 1 );
  k = (long)( (double)n / divisor );
  if ( k < 2 ) k = 2;
  while ( !( is_prime_l( k ) && gcd_l( k, n ) == 1 ) ) k++;
  return( k );
}

/* Reads PIPELINE_ORDER (unset, phi or phi256: phi order; file: input order), PIPELINE_PHI
   (divisor, default phi) and PIPELINE_ORDER_B (points per chunk, default ORDER_B); any other
   PIPELINE_ORDER, a divisor <= 1 or a chunk size < 1 is fatal.
   Side effect: reads the environment. */
static void visit_order( int size, VisitOrder *o )
{
  const char *env = getenv( "PIPELINE_ORDER" );
  const char *phi = getenv( "PIPELINE_PHI" );
  const char *eb = getenv( "PIPELINE_ORDER_B" );
  char *end;
  long b = ORDER_B;
  double div = ( 1.0 + sqrt( 5.0 ) ) / 2.0;   /* default divisor: phi */
  o->b = ORDER_B;
  o->nf = 0;
  o->s = 0;
  if ( env != NULL && strcmp( env, "file" ) == 0 ) return;
  if ( env != NULL && strcmp( env, "phi256" ) != 0 && strcmp( env, "phi" ) != 0 )
    fatal( "PIPELINE_ORDER must be phi, phi256 or file" );
  if ( eb != NULL ) {
    b = strtol( eb, &end, 10 );
    if ( end == eb || *end != '\0' || b < 1 || b > 100000000L )
      fatal( "PIPELINE_ORDER_B must be an integer >= 1" );
  }
  o->b = b;
  if ( phi != NULL ) {
    div = strtod( phi, &end );
    if ( end == phi || *end != '\0' || !( div > 1.0 ) )
      fatal( "PIPELINE_PHI must be a number > 1" );
  }
  o->nf = (long)size / b;
  if ( o->nf < 3 ) { o->nf = 0; return; }         /* fewer than 3 full chunks: input order */
  o->s = auto_step_l( o->nf, div );
  if ( o->s == 1 ) { o->nf = 0; o->s = 0; }       /* step 1 = input order */
}

/* Position in the input list of the i-th visited point, and (*run) the number of visited
   points from i on that are consecutive in the input list (at least 1).
   theoretical invariant: gcd(s, nf) = 1, so i -> position is a permutation of 0..size-1.
   No side effects. */
static long visit_pos( const VisitOrder *o, long i, long size, long *run )
{
  long t;
  if ( o->s == 0 || i >= o->nf * o->b ) { *run = size - i; return( i ); }
  t = i / o->b;
  *run = o->b - i % o->b;
  return( ( t * o->s ) % o->nf * o->b + i % o->b );   /* t*s < nf^2 < 2^63 */
}


static void minimum_ball_blocks( double **pts, int size, int k, const VisitOrder *ord,
                                 const PipeSettings *set,
                                 PipeStats *st, double **sup, int *nsup, double *O,
                                 double *r2_out, int *steps_out, int *enlarged_out,
                                 int *band_out )
{
  double *sub[5];
  int nsub = 2;
  double *base[4];
  int nbase = 0, n_abs = 0, best_found, best_nbase = 0, best_abs = 0;
  double Oc[3], rc, best_O[3] = { 0.0, 0.0, 0.0 }, best_r;
  double *best_base[4];
  double *P, *E;
  double d2, dmax, rp, last_r = 0.0, r2 = 0.0;
  int nblocks = (size + k - 1) / k;
  int b = 0, lo, hi, i, clean = 0, steps = 0, enlarged = 0, support_size, band = 0;
  long q, run, j, n;

  sub[0] = pts[visit_pos( ord, 0, size, &run )];
  sub[1] = pts[visit_pos( ord, 1, size, &run )];
  for ( ;; ) {
    steps++;
    if ( steps > set->max_steps ) fatal( "MiniDisk (blocks): max_steps exceeded" );
    band = 0;                  /* certification check of the ball computed below */

    /* support: as diameter.minimum_ball */
    best_found = 0;
    best_r = HUGE_VAL;
    for ( support_size = 2; support_size < 5; support_size++ ) {
      if ( find_ball( sub, nsub, support_size, st, Oc, &rc, base, &nbase, &n_abs )
           && rc < best_r ) {
        best_found = 1;
        best_r = rc;
        best_O[0] = Oc[0]; best_O[1] = Oc[1]; best_O[2] = Oc[2];
        for ( i = 0; i < nbase; i++ ) best_base[i] = base[i];
        best_nbase = nbase;
        best_abs = n_abs;
        if ( support_size == 2 ) break;
      }
    }
    if ( best_found ) {
      O[0] = best_O[0]; O[1] = best_O[1]; O[2] = best_O[2];
      r2 = best_r;
      for ( i = 0; i < best_nbase; i++ ) sub[i] = best_base[i];
      nsub = best_nbase;
      enlarged = best_abs > 0;
      STAT( st->absorptions += best_abs );
    }
    else {
      /* fallback: keep the previous centre, enlarge the radius to the new point */
      P = sub[nsub-1];
      nsub--;
      d2 = DIST( P, O );
      if ( d2 > r2 ) r2 = d2;
      enlarged = 1;
      STAT( st->fallbacks++ );
    }

    /* block scan until a point to add, or a full cycle of clean blocks */
    for ( ;; ) {
      lo = b * k;
      hi = lo + k < size ? lo + k : size;
      P = NULL;
      dmax = 0.0;
      rp = r2 * PRECISION;
      for ( i = lo; i < hi; i += (int)n ) {   /* runs of points consecutive in the input */
        q = visit_pos( ord, i, size, &run );
        n = run < hi - i ? run : hi - i;
        for ( j = q; j < q + n; j++ ) {
          E = pts[j];
          d2 = DIST( E, O );
          if ( d2 > r2 ) {       /* rare: the common path costs one comparison */
            if ( d2 > rp ) {
              if ( d2 > dmax && !in_set( E, sub, nsub ) ) { dmax = d2; P = E; }
            }
            else if ( !in_set( E, sub, nsub ) ) band = 1;   /* inside by tolerance only */
          }
        }
      }
      b = b + 1 < nblocks ? b + 1 : 0;
      if ( P != NULL && dmax <= r2 * (1 + ETA) ) {
        r2 = dmax;               /* absorption: centre kept, support unchanged */
        enlarged = 1;
        STAT( st->absorptions++ );
        P = NULL;                /* the whole block is now inside */
      }
      if ( P == NULL ) {
        if ( ++clean >= nblocks ) {
          for ( i = 0; i < nsub; i++ ) sup[i] = sub[i];
          *nsup = nsub;
          *r2_out = r2;
          *steps_out = steps;
          *enlarged_out = enlarged;
          *band_out = band;
          return;
        }
        continue;
      }
      break;
    }

    sub[nsub++] = P;
    clean = 0;
    if ( r2 <= last_r ) STAT( st->decreasing_radius++ );
    last_r = r2;
  }
}

/* Block size k for 'size' points from the setting env (NULL or "R256": the rule
   k = min(16384, (size + 4096) / 256); "R512": half of it (11/11/2026, test); else an
   integer >= 1, fixed k); anything else is fatal with message msg. Always >= 1.
   No side effects. */
static int block_size_from( int size, const char *env, const char *msg )
{
  char *end;
  long k;
  if ( env == NULL || strcmp( env, "R256" ) == 0 || strcmp( env, "R512" ) == 0 ) {
    k = ( (long)size + 4096 ) / 256;                      /* empirical, tunable: ~256 blocks */
    if ( k > 16384 ) k = 16384;                           /* empirical, tunable: cap */
    if ( env != NULL && strcmp( env, "R512" ) == 0 ) k /= 2;   /* ~512 blocks */
  }
  else {
    k = strtol( env, &end, 10 );
    if ( end == env || *end != '\0' || k < 1 || k > 100000000L ) fatal( msg );
  }
  return( k < 1 ? 1 : (int)k );
}

/* Blocks of MiniDisk: PIPELINE_K = integer >= 1 (fixed k) or R256 (default when unset).
   Side effect: reads the environment. */
static int block_size( int size )
{
  return( block_size_from( size, getenv( "PIPELINE_K" ),
                           "PIPELINE_K must be an integer >= 1, R256 or R512" ) );
}

/* Setting of the blocks of MaxDist (10/11/2026): PIPELINE_K_MX if set, else PIPELINE_K (the
   former common setting), else NULL (rule R256). Side effect: reads the environment. */
static const char *k_mx_setting( void )
{
  const char *env = getenv( "PIPELINE_K_MX" );
  return( env != NULL ? env : getenv( "PIPELINE_K" ) );
}

/* Blocks of MaxDist, recomputed on the live size: setting of k_mx_setting.
   Side effect: reads the environment. */
static int block_size_mx( int size )
{
  return( block_size_from( size, k_mx_setting(),
                           "PIPELINE_K_MX (or PIPELINE_K) must be an integer >= 1, R256 or R512" ) );
}

/* Reads PIPELINE_COMPACT_F: an integer in [1, 1000000] (default COMPACT_F); anything else is
   fatal. Side effect: reads the environment. */
static long compact_f_param( void )
{
  const char *env = getenv( "PIPELINE_COMPACT_F" );
  char *end;
  long f;
  if ( env == NULL ) return( COMPACT_F );
  f = strtol( env, &end, 10 );
  if ( end == env || *end != '\0' || f < 1 || f > 1000000L )
    fatal( "PIPELINE_COMPACT_F must be an integer in [1, 1000000]" );
  return( f );
}


/* ================================================================ MaxDist */

/* Reverses s[lo..hi). Side effect: s. */
static void reverse_ptr( double **s, int lo, int hi )
{
  double *t;
  for ( hi--; lo < hi; lo++, hi-- ) { t = s[lo]; s[lo] = s[hi]; s[hi] = t; }
}

/* diameter.run_filter: radial elimination around the MEB centre O (radius R).
   theoretical invariant: for P at distance p from O and any Q (|OQ| <= R), |PQ| <= p + R;
   if p <= 2r - R (r = half current diameter), P cannot improve the diameter: eliminated.
   Safety: R' = R sqrt(PRECISION) and margin DELTA: d2 <= (2r - R')^2 (1 - DELTA).
   Survivors are shifted to the front in their order (stable), eliminated points and NULL
   holes cut off; then the array is rotated so that the first survivor at or after the old
   position *mark comes first (the cycle resumes at 0 if there is none).
   Mutates s, *size, *mark (set to 0); returns the eliminated count (holes excluded),
   *live_before = non-NULL points seen. */
static long run_filter( double **s, int *size, double **diameter, const double *O,
                        double R2, PipeStats *st, long *live_before, int *mark )
{
  int new_size, i, new_mark;
  long eliminated = 0, live = 0;
  double r_seed, R_mec, elim_radius, elim_r2;
  double *p;
  (void)st;

  r_seed = sqrt( DIST( diameter[0], diameter[1] ) ) / 2;
  R_mec = sqrt( R2 * PRECISION );
  elim_radius = 2 * r_seed - R_mec;
  if ( !( elim_radius > 0.0 ) ) elim_radius = 0.0;          /* max(0.0, ...) */
  elim_r2 = elim_radius * elim_radius * (1 - DELTA);

  new_size = 0;
  new_mark = -1;
  for ( i = 0; i < *size; i++ ) {
    if ( i == *mark ) new_mark = new_size;   /* survivors before the resume point */
    p = s[i];
    if ( p == NULL ) { STAT( st->null_f++ ); continue; }
    live++;
    if ( DIST( p, O ) <= elim_r2 ) eliminated++;
    else s[new_size++] = p;
  }
  for ( i = new_size; i < *size; i++ ) s[i] = NULL;
  /* s[new_mark] is the first survivor at or after the old resume point (the resume point
     itself if it is still alive); none after it: the cycle resumes at 0 */
  if ( new_mark < 0 || new_mark >= new_size ) new_mark = 0;
  if ( new_mark > 0 ) {                      /* rotation: s[new_mark] first, cyclic order kept */
    reverse_ptr( s, 0, new_mark );
    reverse_ptr( s, new_mark, new_size );
    reverse_ptr( s, 0, new_size );
  }
  *mark = 0;
  *size = new_size;
  *live_before = live;
  return( eliminated );
}

/* MaxDist C search by blocks: cycle over the nblocks blocks of s[0..size) from block *b;
   in a block, the first live point with d2 > radius (strict test); the rest of the block is
   still read (lazy test, windows).
   Returns it (*pos_out its position), or
   NULL after a full cycle. *b is left on the block after the last one read.
   theoretical invariant: NULL only after every live point was tested (full cycle).
   Lazy test (lz): a point with d2 <= lz->elim_r2 is set to NULL (side effect on s) and
   counted. Each block read adds to lz->seen and to the window (holes and lazy
   eliminations counted in lz->win_holes); each full window is
   evaluated at the end of the block that completes it: lz->holes reached sets
   lz->recall = 1 (compaction due). The C found in that block, if any, is returned as usual
   and the compaction runs at the next turn of run_maxdist; otherwise returns NULL with *b on
   the next block (compaction, then a new full cycle).
   C = first candidate of the block (11/11/2026), instead of the farthest from O: the farthest
   is often an extreme point whose local neighbourhood eliminates almost nothing; measured on
   the 3 large models (blk1 and file order, phi or not): MaxDist distances -41 % on average,
   time -11 % (Lucy shuffled -36 %), never worse beyond noise. Same results as the sampling
   of one candidate in k tested the same day (PIPELINE_C_SKIP_F = 1).
   theoretical invariant: a block with at least one candidate returns a C, so NULL still means
   no live point beyond radius. */
static double *outside_block( double **s, int size, int k, int *b, const double *O,
                              double radius, PipeStats *st, int *pos_out, void *lzv )
{
  int nblocks = (size + k - 1) / k, c, i, lo, hi, best;
  double d2;
  double *E;
  LazyState *lz = (LazyState *)lzv;
  (void)st;
  (void)lzv;
  for ( c = 0; c < nblocks; c++ ) {
    lo = *b * k;
    hi = lo + k < size ? lo + k : size;
    best = -1;
    for ( i = lo; i < hi; i++ ) {
      E = s[i];
      if ( E == NULL ) {
        STAT( st->null_c++ );
        lz->win_holes++;
        continue;
      }
      d2 = DIST( E, O );
      if ( d2 > radius ) {            /* candidate C */
        STAT( st->c_cand++ );
        if ( best < 0 ) {             /* the first of the block is C */
          STAT( st->c_cmp++ );
          best = i;
        }
      }
      /* theoretical invariant: same bound as run_filter; elim_r2 <= radius (R' >= AB/2),
         so the branch never meets a C candidate */
      else if ( d2 <= lz->elim_r2 ) {
        s[i] = NULL;
        lz->elim++;
        STAT( st->lazy_elim++ );
        lz->win_holes++;
      }
      lz->tested++;
      STAT( st->lazy_tested++ );
    }
    lz->seen += hi - lo;             /* the whole block was read with the current bound */
    lz->win_read += hi - lo;
    if ( lz->win_read >= lz->win_size ) {   /* window full: decided now, C found or not */
      if ( (double)lz->win_holes >= lz->holes * (double)lz->win_read ) lz->recall = 1;
      lz->win_read = lz->win_holes = 0;
    }
    *b = *b + 1 < nblocks ? *b + 1 : 0;
    /* COMPACT: with a C, a due compaction runs at the next turn of run_maxdist */
    if ( best >= 0 ) { *pos_out = best; return( s[best] ); }
    if ( lz->recall ) return( NULL );       /* compaction due; *b on the next block */
  }
  return( NULL );
}

/* MaxDist D search by blocks (diameter.point_outside_track_near by blocks): cycle over the blocks
   from block *b; in a block, the live D farthest from C with |CD|^2 > apart (strict).
   D found: returns it at the end of its block (*pos_out, *nnear = 0).
   Full cycle: returns NULL and near[0..*nnear-1], the live points with
   d2 <= local_eps_squared(apart, AB, max d2), kept as in diameter.point_outside_track_near.
   *kept = insertions before the final filter.
   theoretical invariant: the maximum stays <= apart while no D is found; NULL only after a
   full cycle, so C can be eliminated. Nesting 4 (cycle / block / point / tests). */
static double *track_near_block( double **s, int size, int k, int *b, const double *C,
                                 double apart, PipeStats *st, NearItem *near, int *nnear,
                                 int *kept, int *pos_out )
{
  int nblocks = (size + k - 1) / k, c, i, j, lo, hi, best, n = 0;
  double AB = apart > 0.0 ? sqrt( apart ) : 0.0;
  double max_d2 = 0.0;
  double bound = AB > 0.0 ? local_eps_squared( apart, AB, max_d2 ) : -1.0;
  double d2, dbest;
  double *E;
  (void)st;
  for ( c = 0; c < nblocks; c++ ) {
    lo = *b * k;
    hi = lo + k < size ? lo + k : size;
    best = -1;
    dbest = apart;
    for ( i = lo; i < hi; i++ ) {
      E = s[i];
      if ( E == NULL ) { STAT( st->null_d++ ); continue; }
      d2 = DIST( E, C );
      if ( d2 > max_d2 ) {
        if ( d2 > apart ) {                       /* D candidate: keep the farthest of the block */
          if ( d2 > dbest ) { dbest = d2; best = i; }
          continue;
        }
        max_d2 = d2;
        bound = AB > 0.0 ? local_eps_squared( apart, AB, max_d2 ) : -1.0;
        if ( d2 <= bound ) { near[n].pos = i; near[n].d2 = d2; n++; }
      }
      else if ( d2 <= bound ) { near[n].pos = i; near[n].d2 = d2; n++; }
    }
    *b = *b + 1 < nblocks ? *b + 1 : 0;
    if ( best >= 0 ) {
      *pos_out = best;
      *nnear = 0;
      *kept = n;
      return( s[best] );
    }
  }
  *kept = n;
  for ( i = 0, j = 0; i < n; i++ )
    if ( near[i].d2 <= bound ) near[j++] = near[i];
  *nnear = j;
  return( NULL );
}


/* Squared radial bound of run_filter for the squared diameter apart and the squared MEB
   radius R2, same arithmetic. No side effects. */
static double lazy_bound( double apart, double R2 )
{
  double e = 2 * ( sqrt( apart ) / 2 ) - sqrt( R2 * PRECISION );
  if ( !( e > 0.0 ) ) e = 0.0;                              /* max(0.0, ...) */
  return( e * e * (1 - DELTA) );
}

/* Window size W = max(k, ceil(size / f)) positions (f = COMPACT_F or PIPELINE_COMPACT_F).
   No side effects. */
static long compact_window( int size, int k, long f )
{
  long w = ( (long)size + f - 1 ) / f;
  return( w > k ? w : k );
}

/* Compaction with a partial radial recall. The positions read by the
   C search since the last improvement form the cyclic interval [*seen_start, mark) of
   length *seen (all of s if *seen >= *size): their live points passed the lazy test with
   the current bound, they are kept without distance. The other live points get the test
   of run_filter (d2 <= elim_r2: eliminated, counted distance). Survivors are shifted in
   their order, holes cut off, then rotated so that the first survivor at or after mark
   comes first (as run_filter); the read part, which ends at mark, then forms the tail:
   *seen_start = new size - its survivors, *seen = its survivors.
   theoretical invariant: keeping a point never changes the diameter; only eliminated
   points need the bound, and they get the same test as run_filter.
   Returns the eliminated count. Errors (fatal): read interval not ending at mark.
   Side effects: s, *size, *seen_start, *seen, stats. */
static long compact_partial( double **s, int *size, const double *O, double elim_r2,
                             int mark, int *seen_start, long *seen, PipeStats *st )
{
  int n = *size, new_size = 0, new_mark = -1, i, all = *seen >= n;
  long eliminated = 0, seen_live = 0;
  double *p;
  (void)st;
  if ( !all && ( *seen_start + *seen ) % n != mark )
    fatal( "COMPACT: the read interval does not end at the resume point" );
  for ( i = 0; i < n; i++ ) {
    if ( i == mark ) new_mark = new_size;
    p = s[i];
    if ( p == NULL ) { STAT( st->null_f++ ); continue; }
    if ( all || ( i - *seen_start + n ) % n < *seen ) seen_live++;       /* read: kept */
    else if ( DIST( p, O ) <= elim_r2 ) { eliminated++; continue; }
    s[new_size++] = p;
  }
  for ( i = new_size; i < n; i++ ) s[i] = NULL;
  if ( new_mark < 0 || new_mark >= new_size ) new_mark = 0;
  if ( new_mark > 0 ) {                      /* rotation: s[new_mark] first, cyclic order kept */
    reverse_ptr( s, 0, new_mark );
    reverse_ptr( s, new_mark, new_size );
    reverse_ptr( s, 0, new_size );
  }
  *size = new_size;
  *seen_start = new_size - (int)seen_live;
  *seen = seen_live;
  return( eliminated );
}


/* ================================================================ survivor copy */

/* Copy of the survivors' coordinates (10/11/2026). After the first radial filter, MaxDist
   reads its m survivors many times; when the input has no spatial coherence they are spread
   over the whole coordinate array of the caller (one cache line, often one page, each).
   If 0 < m <= PIPELINE_COPY * N and 5 m <= N (N = slots of mx), their coordinates are
   copied, in the order of mx, into the unused tail of mx itself: m original pointers at
   mx[m..2m), then 3 m doubles from mx + 2m; mx[i] is redirected to its copy. No extra
   allocation; the copy is freed with mx. PIPELINE_COPY = 0 disables it (default 0.2).
   theoretical invariant: the copy is exact (same doubles), so every distance, decision and
   counter is unchanged; only addresses change.
   theoretical invariant: after the copy, MaxDist never writes at an index >= m (the live
   size only decreases; run_filter and compact_partial write NULL below the old size only),
   so the tail stays intact. */
static const double COPY_DEFAULT = 0.2;   /* empirical, tunable: default PIPELINE_COPY (10/11/2026:
                                             copy on; Lucy blk1 x4.6, statuette blk1 x4, never
                                             slower on the 3 large models, machine 2) */
static const double COPY_MAX = 0.2;       /* theoretical invariant: 5 m <= N slots needed */

typedef struct {
  long m;                  /* survivors copied, 0: no copy */
  double *coords;          /* 3 m doubles, in the tail of mx */
  double **orig;           /* m original pointers, in the tail of mx */
} SurvivorCopy;

/* Reads PIPELINE_COMPACT_HOLES: a number in (0, 1] (default COMPACT_HOLES); anything else is
   fatal. 1 means a compaction only when a whole window is holes. Side effect: reads the
   environment. */
static double compact_holes_param( void )
{
  const char *env = getenv( "PIPELINE_COMPACT_HOLES" );
  char *end;
  double h;
  if ( env == NULL ) return( COMPACT_HOLES );
  h = strtod( env, &end );
  if ( end == env || *end != '\0' || !( h > 0.0 && h <= 1.0 ) )
    fatal( "PIPELINE_COMPACT_HOLES must be a number in (0, 1]" );
  return( h );
}

/* Reads PIPELINE_COPY: a number in [0, COPY_MAX] (default COPY_DEFAULT); anything else is
   fatal. Side effect: reads the environment. */
static double copy_fraction( void )
{
  const char *env = getenv( "PIPELINE_COPY" );
  char *end;
  double f;
  if ( env == NULL ) return( COPY_DEFAULT );
  f = strtod( env, &end );
  if ( end == env || *end != '\0' || !( f >= 0.0 && f <= COPY_MAX ) )
    fatal( "PIPELINE_COPY must be a number in [0, 0.2]" );
  return( f );
}

/* Copies the coordinates of the m live points mx[0..m) into the tail of mx (cap slots
   allocated) if frac > 0, 0 < m <= frac * cap and 5 m <= cap; redirects mx[i] to its copy.
   Returns the count copied (0: none). Errors (fatal): pointers and doubles of different
   sizes while frac > 0. Side effects: mx (pointers redirected, tail overwritten), *cp. */
static long copy_survivors( double **mx, int m, int cap, double frac, SurvivorCopy *cp )
{
  int i;
  double *c;
  cp->m = 0;
  cp->coords = NULL;
  cp->orig = NULL;
  if ( !( frac > 0.0 ) || m < 1 ) return( 0 );
  if ( sizeof( double * ) != sizeof( double ) )
    fatal( "PIPELINE_COPY: pointers and doubles of different sizes" );
  if ( (double)m > frac * (double)cap || 5L * (long)m > (long)cap ) return( 0 );
  cp->orig = mx + m;
  cp->coords = (double *)( mx + 2 * (long)m );   /* malloc'ed array: aligned for double */
  for ( i = 0; i < m; i++ ) {
    c = cp->coords + 3 * (long)i;
    cp->orig[i] = mx[i];
    c[0] = mx[i][0];
    c[1] = mx[i][1];
    c[2] = mx[i][2];
    mx[i] = c;
  }
  cp->m = m;
  return( m );
}

/* Pointer into the caller's list for p: p itself unless it points into the copy.
   Errors (fatal): p inside the copy but not at the start of a point. No side effects. */
static double *original_point( const SurvivorCopy *cp, double *p )
{
  uintptr_t a = (uintptr_t)p, lo, hi, step = 3 * sizeof( double );
  if ( cp->m == 0 ) return( p );
  lo = (uintptr_t)cp->coords;
  hi = (uintptr_t)( cp->coords + 3 * cp->m );
  if ( a < lo || a >= hi ) return( p );
  if ( ( a - lo ) % step != 0 ) fatal( "PIPELINE_COPY: pointer inside a copied point" );
  return( cp->orig[ ( a - lo ) / step ] );
}


/* diameter.run_maxdist on mx[0..size-1] (a copy of the pointers, mutated: NULL holes,
   compaction). seed = longest pair of the MEB support, O and R2 from MiniDisk.
   near: work array of 'size' items. Outputs pair[0..1]; returns the squared diameter.
   Loop: find a live C outside ball(O, AB/2) (strict test); find a live D with |CD| > AB.
   D found: [C, D] becomes the diameter. None: C eliminated, with its neighbourhood within
   eps (local_neighborhood_elim, no distance). Lazy radial test in the C search and
   compactions by windows (see LazyState, compact_partial). Survivor copy after the first
   filter (see SurvivorCopy); pair[0..1] always point into the caller's list. */
static double run_maxdist( double **mx, int size, double **seed, const double *O, double R2,
                           double copy_frac, double compact_holes, long compact_f,
                           PipeStats *st,
                           NearItem *near, double **pair )
{
  double *diameter[2];
  double *C, *D;
  double apart = 0.0, radius = 0.0;
  int steps = 1, prev_steps = 0, C_pos, D_pos, nnear, kept, i;
  long elim, live_before, n_loc;
  int mark;
  int kmx, bcur = 0;         /* block size on the live size, current block */
  int cap = size;            /* slots of mx (tail used by the survivor copy) */
  long n_copy;
  SurvivorCopy cp;
  void *lzp = NULL;
  LazyState lz;
  lz.holes = compact_holes;
  lz.elim_r2 = 0.0;
  lz.tested = lz.elim = 0;
  lz.recall = 0;
  lzp = &lz;

  if ( !( R2 != 0.0 ) ) fatal( "MaxDist: MEB squared radius is 0" );
  diameter[0] = seed[0];
  diameter[1] = seed[1];
  mark = 0;                          /* first filter: scan starts at 0 */
  elim = run_filter( mx, &size, diameter, O, R2, st, &live_before, &mark );
  STAT( st->elim_radial += elim );
  STAT( st->d_filter0 = st->ndist - st->md_dist );
  TIME_MARK( 3 );
  n_copy = copy_survivors( mx, size, cap, copy_frac, &cp );   /* before any block */
  TIME_MARK( 4 );
  STAT( st->copied = n_copy );
  (void)n_copy;
  kmx = block_size_mx( size );
  lz.win_size = compact_window( size, kmx, compact_f );
  lz.win_read = lz.win_holes = 0;
  lz.seen_start = 0;
  lz.seen = 0;

  for ( ;; ) {
    if ( steps != prev_steps ) {
      apart = DIST( diameter[0], diameter[1] );
      radius = apart / 4;            /* squared radius of a ball of diameter |CD| */
      lz.elim_r2 = lazy_bound( apart, R2 );
      lz.tested = lz.elim = 0;       /* counts restart with the new bound */
      /* new bound: nothing read yet with it; the C search resumes at block bcur */
      lz.seen_start = bcur * kmx;
      lz.seen = 0;
      prev_steps = steps;
    }

    /* Due compaction, between two calls: the neighbourhood positions are consumed and the
       read interval ends at the resume point (no D: the D search made a full cycle back to
       it; D found: the improvement above reset it, so every point gets the new bound). */
    if ( lz.recall ) {
      long d_before;
#ifdef _PIPELINE_STATS_
      d_before = st->ndist;
#else
      d_before = 0;
#endif
      elim = compact_partial( mx, &size, O, lz.elim_r2, bcur * kmx, &lz.seen_start, &lz.seen,
                              st );
      STAT( st->d_recalls += st->ndist - d_before );
      STAT( st->elim_radial += elim );
      STAT( st->elim_radial_recalls += elim );
      STAT( st->compactions++ );
      (void)d_before;
      (void)live_before;
      (void)elim;
      kmx = block_size_mx( size );   /* blocks redefined on the compacted array */
      bcur = 0;                      /* = resume point, rotated to the front */
      lz.win_size = compact_window( size, kmx, compact_f );
      lz.win_read = lz.win_holes = 0;
      lz.recall = 0;
      continue;
    }

    /* strict test (tol 1.0): |OP|, |OQ| <= AB/2 implies |PQ| <= AB for any O */
    C = outside_block( mx, size, kmx, &bcur, O, radius, st, &C_pos, lzp );
    if ( C == NULL && lz.recall ) continue;  /* compaction at the top of the loop */
    if ( C == NULL ) break;          /* full cycle: no live point outside */
    D = track_near_block( mx, size, kmx, &bcur, C, apart, st, near, &nnear, &kept, &D_pos );
    STAT( st->local_kept += kept );
    if ( D == NULL ) {
      STAT( st->elim_c++ );
      /* local_neighborhood_elim: theoretical invariant |FQ| <= eps + m <= AB */
      mx[C_pos] = NULL;
      n_loc = 0;
      for ( i = 0; i < nnear; i++ )
        if ( mx[near[i].pos] != NULL ) { mx[near[i].pos] = NULL; n_loc++; }
      STAT( st->elim_local += n_loc );
      STAT( st->local_triggers += n_loc > 0 ? 1 : 0 );
      continue;
    }

    diameter[0] = C;
    diameter[1] = D;
    steps++;

  }
  STAT( st->mx_steps = steps );
  TIME_MARK( 5 );
  pair[0] = original_point( &cp, diameter[0] );
  pair[1] = original_point( &cp, diameter[1] );
  return( apart );
}


/* ================================================================ entry point */

#ifdef _PIPELINE_STATS_
static void print_stats( const PipeStats *st, int n )
{
  fprintf( stderr, "pipeline_stats N=%d md_steps=%d md_dist=%ld mx_run=%d mx_steps=%d "
           "mx_dist=%ld d_filter0=%ld d_recalls=%ld degenerate=%d decreasing_radius=%d "
           "absorptions=%d fallbacks=%d relaunches=%d elim_c=%ld elim_local=%ld "
           "elim_radial=%ld elim_radial_recalls=%ld radial_recalls=%ld local_triggers=%ld "
           "local_kept=%ld lazy_tested=%ld lazy_elim=%ld null_c=%ld null_d=%ld null_f=%ld "
           "compactions=%ld copied=%ld c_cand=%ld c_cmp=%ld\n",
           n, st->md_steps, st->md_dist, st->mx_run, st->mx_steps,
           st->ndist - st->md_dist, st->d_filter0, st->d_recalls, st->degenerate,
           st->decreasing_radius, st->absorptions, st->fallbacks, st->relaunches,
           st->elim_c, st->elim_local, st->elim_radial, st->elim_radial_recalls,
           st->radial_recalls, st->local_triggers, st->local_kept, st->lazy_tested,
           st->lazy_elim, st->null_c, st->null_d, st->null_f, st->compactions,
           st->copied, st->c_cand, st->c_cmp );
}
#endif

#ifdef _PIPELINE_TIMES_
/* One line 'pipeline_times' on stderr: durations (s) of the phases. Without MaxDist, only md
   and total are non-zero. Side effect: stderr. */
static void print_times( const PipeStats *st )
{
  const double *t = st->tm;
  int mx = t[2] > 0.0;
  fprintf( stderr, "pipeline_times md=%.6f prep=%.6f filter0=%.6f copy=%.6f mx=%.6f "
           "free=%.6f total=%.6f\n",
           ( mx ? t[1] : t[6] ) - t[0], mx ? t[2] - t[1] : 0.0, mx ? t[3] - t[2] : 0.0,
           mx ? t[4] - t[3] : 0.0, mx ? t[5] - t[4] : 0.0, mx ? t[6] - t[5] : 0.0,
           t[6] - t[0] );
}
#endif

/* diameter.pipeline_diameter, MiniDisk and MaxDist by blocks.
   Side effects: allocates and frees the work arrays (MaxDist: N pointers + N NearItem);
   writes theDiam; stderr (stats, errors); exit on error. theList is not modified. */
double _PipelineDiameterInOneList( typeSegment *theDiam,
                                   double **theList,
                                   const int first,
                                   const int last,
                                   const int dim )
{
  const PipeSettings *set = &DEFAULT_SETTINGS;
  PipeStats stats, *st = &stats;
  double **pts = theList + first;
  int size = last - first + 1;
  double *sup[4] = { NULL, NULL, NULL, NULL }, *seed[2], *pair[2];
  int nsup = 0, md_steps, enlarged, band = 0, i, j;
  double O[3], R2, d, best, sq;
  double **mx;
  NearItem *near;
  VisitOrder ord;
  long q, run, m;
  double copy_frac, compact_holes;
  long compact_f;

  if ( dim != 3 ) fatal( "dimension must be 3" );
  if ( size < 2 ) fatal( "at least 2 points are required" );
  {
    PipeStats zero = { 0 };
    stats = zero;
  }

  TIME_MARK( 0 );
  visit_order( size, &ord );
  copy_frac = copy_fraction();       /* read on every call: an invalid value is always fatal */
  compact_holes = compact_holes_param();   /* idem */
  compact_f = compact_f_param();           /* idem */
  (void)block_size_mx( size );             /* idem: checks PIPELINE_K_MX even without MaxDist */
  {
    PipeSettings bset = *set;
    int k = block_size( size );
    bset.max_steps = 1000 + 4 * ( (size + k - 1) / k );   /* empirical, tunable: safety bound */
    minimum_ball_blocks( pts, size, k, &ord, &bset, st, sup, &nsup, O, &R2, &md_steps, &enlarged,
                         &band );
#ifdef _PIPELINE_STATS_
    fprintf( stderr, "pipeline_blocks k=%d nblocks=%d order_nf=%ld order_s=%ld order_b=%ld "
             "k_mx=%s compact_f=%ld compact_holes=%g copy=%g\n", k,
             (size + k - 1) / k, ord.nf, ord.s, ord.b,
             k_mx_setting() != NULL ? k_mx_setting() : "R256", compact_f, compact_holes,
             copy_frac );
#endif
  }
  STAT( st->md_steps = md_steps );
  STAT( st->md_dist = st->ndist );

  /* theoretical invariant: every point lies in the ball of diameter AB => AB is the
     diameter. Certified only if the final ball is exactly that ball (no ETA enlargement)
     and every other point is strictly inside it (no point inside by the PRECISION
     tolerance only: band == 0). Otherwise MaxDist runs. */
  if ( nsup == 2 && !enlarged && !band ) {
    pair[0] = sup[0];
    pair[1] = sup[1];
    sq = plain_dist( pair[0], pair[1] );
  }
  else {
    /* seed = longest pair of the support (first maximum, as Python max), not counted */
    best = -1.0;
    seed[0] = sup[0]; seed[1] = sup[1];
    for ( i = 0; i < nsup; i++ )
      for ( j = i + 1; j < nsup; j++ ) {
        d = plain_dist( sup[i], sup[j] );
        if ( d > best ) { best = d; seed[0] = sup[i]; seed[1] = sup[j]; }
      }
    TIME_MARK( 1 );
    near = (NearItem *)malloc( size * sizeof( NearItem ) );
    if ( near == NULL ) fatal( "allocation failed" );
    mx = (double **)malloc( size * sizeof( double * ) );   /* pts belongs to the caller */
    if ( mx == NULL ) fatal( "allocation failed" );
    for ( i = 0; i < size; i += (int)run )   /* MaxDist list in the visit order */
      for ( q = visit_pos( &ord, i, size, &run ), m = 0; m < run; m++ ) mx[i + m] = pts[q + m];
    STAT( st->mx_run = 1 );
    TIME_MARK( 2 );
    sq = run_maxdist( mx, size, seed, O, R2, copy_frac, compact_holes, compact_f, st,
                     near, pair );
    free( near );
    free( mx );
  }
  TIME_MARK( 6 );

#ifdef _PIPELINE_STATS_
  print_stats( st, size );
#endif
#ifdef _PIPELINE_TIMES_
  print_times( st );
#endif
  theDiam->extremity1 = pair[0];
  theDiam->extremity2 = pair[1];
  theDiam->squareDiameter = sq;
  return( sq );
}
