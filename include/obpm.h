// obpm.h
#ifndef _OBPM_H_
#define _OBPM_H_

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <ctype.h>
#include <limits.h>
#include <assert.h>

#ifdef _OPENMP
#include <omp.h>
#endif

// extern "C" は標準/OpenMP ヘッダの include より後ろで開く。
// GCC 15 の omp.h は C++ ではテンプレートを宣言するため、extern "C" の内側で
// include すると "template with C linkage" でコンパイルエラーになる
// (標準ヘッダは自前で C++ に対応しているので外側に置いて問題ない)。
#ifdef __cplusplus
extern "C" {
#endif

#define PROGRAM "OpenBPM"
#define VERSION_MAJOR (4)
#define VERSION_MINOR (2)
#define VERSION_BUILD (1)

#ifdef MAIN
#define EXTERN
#else
#define EXTERN extern
#endif

#define FN_log      "obpm.log"
#define FN_geom3d_0 "geom3d.htm"
#define FN_ev2d_0   "ev2d.htm"
#define FN_ev3d_0   "ev3d.htm"
#define FN_geom3d_1 "geom.ev3"
#define FN_ev2d_1   "ev.ev2"
#define FN_ev3d_1   "ev.ev3"
#define FN_far0d    "far0d.log"
#define FN_far1d    "far1d.log"
#define FN_far2d    "far2d.log"
#define FN_near1d   "near1d.log"
#define FN_near2d   "near2d.log"
#define FN_feed     "feed.log"
#define FN_point    "point.log"

#define PI     (4.0*atan(1.0))
#define SPEED_OF_LIGHT (2.99792458e8)
#define MU0    (4*PI*1e-7)
#define EPS0   (1/(SPEED_OF_LIGHT*SPEED_OF_LIGHT*MU0))
#define ETA0   (SPEED_OF_LIGHT*MU0)
#define EPS    (1e-6)
#define EPS2   (EPS*EPS)
#define DTOR   (PI/180)

// launch = mode で重ね合わせられるモードの最大数
#define BPM_MAX_LAUNCH_MODES 8
#define PEC    (1)

#define NA(i,j,k) ((i)*Ni+(j)*Nj+(k)*Nk+N0)

#define EX(i,j,k) Ex[NA(i,j,k)]
#define EY(i,j,k) Ey[NA(i,j,k)]
#define EZ(i,j,k) Ez[NA(i,j,k)]
#define HX(i,j,k) Hx[NA(i,j,k)]
#define HY(i,j,k) Hy[NA(i,j,k)]
#define HZ(i,j,k) Hz[NA(i,j,k)]

#define IEX(i,j,k) iEx[NA(i,j,k)]
#define IEY(i,j,k) iEy[NA(i,j,k)]
#define IEZ(i,j,k) iEz[NA(i,j,k)]
#define IHX(i,j,k) iHx[NA(i,j,k)]
#define IHY(i,j,k) iHy[NA(i,j,k)]
#define IHZ(i,j,k) iHz[NA(i,j,k)]

#define PATHSIZE 4096    // ファイル名の最大長 (BUFSIZ は MSVC では 512 しかない)
#define LINESIZE 16384   // 入力ファイル 1 行の最大長 (BUFSIZ は MSVC では 512 しかない)
#define MAX(x,y) ((x) > (y) ? (x) : (y))
#define MIN(x,y) ((x) < (y) ? (x) : (y))
#define NINT(l,d) ((int)((l) / (d) + 0.5))

#if defined(_DOUBLE)
#define real_t double
#define MPI_REAL_T MPI_DOUBLE
#else
#define real_t float
#define MPI_REAL_T MPI_FLOAT
#endif

#if defined(_ID64)
#define id_t int64_t
#define MAXMATERIAL ((int64_t)1 << 47)
#elif defined(_ID32)
#define id_t int
#define MAXMATERIAL ((int64_t)1 << 31)
#elif defined(_ID16)
#define id_t unsigned short
#define MAXMATERIAL (1 << 16)
#else
#define id_t unsigned char
#define MAXMATERIAL (1 << 8)
#endif

// struct

typedef struct {double r, i;} d_complex_t;
typedef struct {float  r, i;} f_complex_t;

typedef struct {
	id_t   m;                 // material id = 0,1,2,...
	int    shape;             // shape, 1:rectangle, 2:sphere, ...
	double g[8];              // geometry [m]
} geometry_t;                 // geometry

typedef struct {
	int    type;              // 1:normal, 2:dispersion
	double epsr, esgm;        // Eps-r, E-sigma[S/m]
	double amur, msgm;        // Mu-r, M-sigma[1/Sm]
	double einf, ae, be, ce;  // dispersion parameters
	real_t edisp[3];          // dispersion factors;
} material_t;                 // material

typedef struct {
	char   dir;               // direction : X/Y/Z
	int    i, j, k;           // position index
	double dx, dy, dz;        // cell size
	double volt;              // voltage [V]
	double delay;             // delay time [sec]
	double z0;                // feed impedance [ohm]
} feed_t;                     // feed

typedef struct {
	double theta, phi;        // direction
	double ei[3], hi[3];      // E and H unit vector
	double ri[3], r0[3], ai;  // incidence vector and factor
	int    pol;               // polarization : 1=V, 2=H
} planewave_t;                // plane wave incidence

typedef struct {
	char   dir;               // direction : X/Y/Z
	int    i, j, k;           // position index
	double dx, dy, dz;        // cell size
} point_t;                    // point

typedef struct {
	char   dir;               // direction : X/Y/Z
	int    i, j, k;           // position index
	double dx, dy, dz;        // cell size
	double fctr;              // scheme factor [1/(m*m)]
	double e, esum;           // scheme term
} inductor_t;                 // inductor

typedef struct {
	char   dir;               // direction : X/Y/Z/V/H
	int    div;               // division of angle 360 deg
	double angle;             // V/H constant angle [deg]
} far1d_t;                    // far1d field

typedef struct {
	int    divtheta, divphi;  // division in theta and phi
} far2d_t;                    // far2d field

typedef struct {
	char   cmp[3];            // component : E/Ex/Ey/Ez/H/Hx/Hy/Hz
	char   dir;               // direction : X/Y/Z
	double pos1, pos2;        // position
	int    id1, id2;          // node index
} near1d_t;                   // near1d field

typedef struct {
	char   cmp[3];            // component : E/Ex/Ey/Ez/H/Hx/Hy/Hz
	char   dir;               // direction : X/Y/Z
	double pos0;              // position
	int    id0;               // node index
} near2d_t;                   // near2d field

typedef struct {
	int    i, j, k;           // index
	int    i1, j1, k1;        // inner index
	real_t f, g;              // factor
} mur_t;                      // Mur

typedef struct {
	int    i, j, k;           // index
	id_t   m;                 // boundary material number
} pml_t;                      // PML

typedef struct {
	int     i, j, k;         // index
	real_t  f1, f2, f3;      // factor
} dispersion_t;              // dispersion

typedef struct {
	int    db;                // dB (0/1)
	int    user;              // 0/1 : auto/user
	double min, max;          // min, max
	int    div;               // division
} scale_t;                    // scale

typedef struct {
	double nx, ny, nz;
	double x, y, z;
	double ds;
} surface_t;

EXTERN struct {
	int    l;                 // layer
	double m;                 // order
	double r0;                // reflection
} cPML;                       // PML

EXTERN struct {
	int    maxiter;           // max iteraions
	int    nout;              // output interval
	double converg;           // convergence
} Solver;                     // solver

typedef struct {
	id_t   m;                 // material id
	double beta;              // TPA coefficient beta [cm/GW] (input unit)
} tpab_t;                     // two-photon absorption (BPM)

EXTERN int          NTpaB;    // number of TPA materials (BPM)
EXTERN tpab_t       *TpaB;    // TPA coefficients (BPM)

EXTERN struct {
	int    npoints;           // number of sweep points (0 = off : single run)
	double pmin, pmax;        // input power range [W]
	int    logscale;          // 0 = linear, 1 = log spacing
} PowerSweep;                 // input power sweep (BPM, activation curve)

EXTERN struct {
	double w0;                // gaussian beam waist (1/e^2 intensity radius) [m] (0 = auto)
	double x0, y0;            // beam center [m]
	int    center;            // 1 = beam center specified by input
	double n0;                // reference refractive index (0 = auto)
	double RoC;               // bend radius of curvature [m] (0 = straight)
	double bendDir;           // bend direction [deg] (0 = +x)
	double rho_e;             // effective elasto-optic coefficient
	int    pol;               // polarization: 0 = scalar, 1 = x (semivectorial), 2 = y, 3 = full-vector
	double polAngle;          // full-vector の入射偏波角 [deg] (0 = x, 90 = y, 既定 0)
	int    wideangle;         // 0 = paraxial, 1 = wide-angle Pade(1,1) (ADI split), 2 = Pade(1,1) unsplit
	double evdamp;            // evanescent-wave damping coefficient (dimensionless, 0 = off)
	int    yee;               // full-vector field on a staggered (Yee) grid (0 = off, 1 = on)
	int    smooth;            // sub-cell permittivity averaging, smooth x smooth points per cell (0, 1 = off, default)
	double tiltx, tilty;      // beam tilt angle [deg]
	double feedx, feedy;     // position of feed #1 [m] (default beam center)
	int    frames;            // |E(x,y)|^2 snapshot interval [z-steps] (0 = off)
	int    framesComplex;     // 1 = also record complex field (frames_r/frames_i)
	int    nmodes;            // number of modes to solve at input plane (0 = off)
	int    modeExcite;        // 1 = excite with fundamental mode (mode-matched)
	double taper;             // transverse scale ratio at output (1 = no taper)
	double twist;             // twist rate [deg/m] (0 = no twist)
	int    symx;              // mirror at x = xmin : 0 = none, 1 = symmetric, 2 = anti
	int    symy;              // mirror at y = ymin : 0 = none, 1 = symmetric, 2 = anti
	int    launchMode;        // launch: -1 = gaussian (default), >=0 = guided mode #m (先頭モード)
	int    wlsweep;           // 1 = sweep all frequency2 points (0 = first only, default)
	int    launchNModes;      // number of superposed modes (0 = gaussian)
	int    launchIdx[BPM_MAX_LAUNCH_MODES];    // mode indices
	double launchCoef[BPM_MAX_LAUNCH_MODES];   // superposition coefficients
	char   ripfile[1024];     // refractive index profile file ("" = use geometry)
	double pmlw;              // PML (complex coordinate stretching) width [m] (0 = off, use legacy absorber)
	double pmlR0;             // PML target round-trip amplitude reflection at grazing incidence
} BPM;                        // BPM (beam propagation method)

typedef struct {
	int jhy_x[2], khy_x[2], jhz_x[2], khz_x[2], numhy_x, numhz_x, ip[4];
	int khz_y[2], ihz_y[2], khx_y[2], ihx_y[2], numhz_y, numhx_y, jp[4];
	int ihx_z[2], jhx_z[2], ihy_z[2], jhy_z[2], numhx_z, numhy_z, kp[4];
} bid_t;  // MPI

// solver

EXTERN int          VECTOR;                  // 0=no-vector, 1=vector

EXTERN char         Title[256];              // title
EXTERN int          NLoad;                   // load の行数 (R / C / L。BPM では無視して警告する)
EXTERN char         InputPath[PATHSIZE];     // 入力 .ofd のパス (ripfile の相対解決用)
EXTERN char         InputWarn[4096];         // 入力の警告 (input_data が画面にも出す。main がログへ書く)
EXTERN int          UniformMesh;             // 1 : 不均一メッシュを等間隔に置き直す (BPM 用。input_data の前に設定, 既定 0)
EXTERN double       MeshRange[3][2];         // 置き直した軸の元のセル幅 [最小, 最大] (x/y/z。0 = 置き直していない)

EXTERN int          Nx, Ny, Nz;              // number of cells
EXTERN int          iMin, iMax, jMin, jMax, kMin, kMax;  // non-MPI : 0, Nx, 0, Ny, 0, Nz
EXTERN int64_t      Ni, Nj, Nk, N0;          // array index
EXTERN int64_t      NN;                      // array size

EXTERN double       *Xn, *Yn, *Zn;           // node
EXTERN double       *Xc, *Yc, *Zc;           // cell center
EXTERN real_t       *RXn, *RYn, *RZn;        // (SPEED_OF_LIGHT * dt) / d (node)
EXTERN real_t       *RXc, *RYc, *RZc;        // (SPEED_OF_LIGHT * dt) / d (cell center)

EXTERN int64_t      NMaterial;               // number of materials
EXTERN material_t   *Material;               // material

EXTERN int64_t      NGeometry;               // number of geometries
EXTERN geometry_t   *Geometry;               // geometry

EXTERN int          NFeed;                   // number of feeds
EXTERN feed_t       *Feed;                   // feed
EXTERN double       rFeed;                   // internal resistor
 
EXTERN int          IPlanewave;              // 0/1 : plane wave ?
EXTERN planewave_t  Planewave;               // plane wave

EXTERN int          NPoint;                  // number of points
EXTERN point_t      *Point;                  // point

EXTERN int          NInductor;               // number of inductors
EXTERN inductor_t   *Inductor;               // inductor

EXTERN int          iABC;                    // ABC: 0=Mur, 1=PML
EXTERN int          PBCx, PBCy, PBCz;        // PBC (0/1)

EXTERN real_t       *Ex, *Ey, *Ez;           // E
EXTERN real_t       *Hx, *Hy, *Hz;           // H

EXTERN id_t         *iEx, *iEy, *iEz;        // material ID of E
EXTERN id_t         *iHx, *iHy, *iHz;        // material ID of H

EXTERN real_t       *C1, *C2;                // E factor
EXTERN real_t       *D1, *D2;                // H factor
EXTERN real_t       *K1Ex, *K2Ex, *K1Ey, *K2Ey, *K1Ez, *K2Ez;  // E factor
EXTERN real_t       *K1Hx, *K2Hx, *K1Hy, *K2Hy, *K1Hz, *K2Hz;  // H factor

EXTERN int64_t      numMurHx, numMurHy, numMurHz;
EXTERN mur_t        *fMurHx, *fMurHy, *fMurHz;

EXTERN real_t       *Exy, *Exz, *Eyz, *Eyx, *Ezx, *Ezy;
EXTERN real_t       *Hxy, *Hxz, *Hyz, *Hyx, *Hzx, *Hzy;
EXTERN int64_t      numPmlEx, numPmlEy, numPmlEz;
EXTERN int64_t      numPmlHx, numPmlHy, numPmlHz;
EXTERN pml_t        *fPmlEx, *fPmlEy, *fPmlEz;
EXTERN pml_t        *fPmlHx, *fPmlHy, *fPmlHz;
EXTERN real_t       *gPmlXn, *gPmlYn, *gPmlZn;
EXTERN real_t       *gPmlXc, *gPmlYc, *gPmlZc;
EXTERN real_t       *rPmlE, *rPmlH, *rPml;

EXTERN real_t       *DispersionEx, *DispersionEy, *DispersionEz;
EXTERN dispersion_t *mDispersionEx, *mDispersionEy, *mDispersionEz;
EXTERN int64_t      numDispersionEx, numDispersionEy, numDispersionEz;

EXTERN double       Dt, Tw;                  // time step, pulse width [sec]
EXTERN int          NFreq1, NFreq2;          // number of frequencies
EXTERN double       *Freq1, *Freq2;          // frequency

EXTERN int          Ntime;                   // time steps

EXTERN size_t       Iter_size;               // size of Eiter/Hiter
EXTERN int          Niter;                   // number of E/H average of iteration
EXTERN double       *Eiter, *Hiter;          // E/H average of iteration

EXTERN size_t       Feed_size;               // size of Vfeed/Ifeed
EXTERN double       *VFeed, *IFeed;          // V and I waveform
EXTERN d_complex_t  *Zin;                    // input impedance
EXTERN double       *Ref;                    // reflection
EXTERN double       *Pin[2];                 // input feed power (for far field gain, matching loss)

EXTERN size_t       Point_size, Spara_size;  // size of EPoint, Spara
EXTERN double       *VPoint;                 // V waveform at points
EXTERN d_complex_t  *Spara;                  // S-parameter

EXTERN d_complex_t  *cEdft, *cHdft;          // DFT factor
EXTERN d_complex_t  *cFdft;                  // normalization DFT factor

EXTERN float        *cEx_r, *cEy_r, *cEz_r, *cHx_r, *cHy_r, *cHz_r;
EXTERN float        *cEx_i, *cEy_i, *cEz_i, *cHx_i, *cHy_i, *cHz_i;

EXTERN int64_t      NSurface;
EXTERN surface_t    *Surface;
EXTERN d_complex_t  **SurfaceEx, **SurfaceEy, **SurfaceEz;
EXTERN d_complex_t  **SurfaceHx, **SurfaceHy, **SurfaceHz;

EXTERN int64_t      NGline;                  // number of geometry lines
EXTERN double       (*Gline)[2][3];          // geometery lines
EXTERN id_t         *MGline;                 // material-id of geometry lines

EXTERN int          Plot3dGeom;              // plot geometry 3D

EXTERN int          commSize, commRank;      // MPI
EXTERN int          Npx, Npy, Npz, Ipx, Ipy, Ipz;  // block
EXTERN float        *g_cEx_r, *g_cEy_r, *g_cEz_r, *g_cHx_r, *g_cHy_r, *g_cHz_r;
EXTERN float        *g_cEx_i, *g_cEy_i, *g_cEz_i, *g_cHx_i, *g_cHy_i, *g_cHz_i;
EXTERN bid_t        Bid;
EXTERN real_t       *Sendbuf_hy_x, *Sendbuf_hz_x, *Sendbuf_hz_y, *Sendbuf_hx_y, *Sendbuf_hx_z, *Sendbuf_hy_z;
EXTERN real_t       *Recvbuf_hy_x, *Recvbuf_hz_x, *Recvbuf_hz_y, *Recvbuf_hx_y, *Recvbuf_hx_z, *Recvbuf_hy_z;

// post

EXTERN int          HTML;                    // 0=ev, 1=HTML

EXTERN int          MatchingLoss;            // include matching loss (0/1)

EXTERN int          Piter;                   // iteration (0/1)
EXTERN int          Pfeed;                   // feed (0/1)
EXTERN int          Ppoint;                  // point (0/1)

EXTERN int          IFreq[6];                // frequency char.s (0/1)
EXTERN scale_t      FreqScale[6];            // scale
EXTERN int          Freqdiv;                 // x-axis division

EXTERN int          IFar0d;                  // frequency char of far0d (0/1)
EXTERN double       Far0d[2];                // theta, phi [deg]
EXTERN scale_t      Far0dScale;              // scale

EXTERN int          NFar1d;                  // number of far1d
EXTERN far1d_t      *Far1d;                  // parameters
EXTERN int          Far1dStyle;              // style (0/1)
EXTERN int          Far1dComp[3];            // component (0/1)
EXTERN int          Far1dNorm;               // normalize (0/1)
EXTERN scale_t      Far1dScale;              // scale

EXTERN int          NFar2d;                  // number of far2d
EXTERN far2d_t      Far2d;                   // parameters
EXTERN int          Far2dComp[7];            // component (0/1)
EXTERN scale_t      Far2dScale;              // scale
EXTERN double       Far2dObj;                // size pf objects

EXTERN int          NNear1d;                 // number of near1d
EXTERN near1d_t     *Near1d;                 // parameters
EXTERN scale_t      Near1dScale;             // scale
EXTERN int          Near1dNoinc;             // exlude planewave incidence (0/1)
EXTERN d_complex_t  *Near1dEx, *Near1dEy, *Near1dEz;  // near1d field E
EXTERN d_complex_t  *Near1dHx, *Near1dHy, *Near1dHz;  // near1d field H

EXTERN int          NNear2d;                 // number of near2d
EXTERN near2d_t     *Near2d;                 // parameters
EXTERN int          Near2dDim[2];            // plot 2d/3d (0/1)
EXTERN int          Near2dFrame;             // animation frames
EXTERN scale_t      Near2dScale;             // scale
EXTERN int          Near2dContour;           // contour (0/1/2/3)
EXTERN int          Near2dObj;               // object (0/1)
EXTERN int          Near2dNoinc;             // exlude planewave incidence (0/1)
EXTERN int          Near2dIzoom;             // zoom ? (0/1)
EXTERN double       Near2dHzoom[2];          // zoom (horizontal)
EXTERN double       Near2dVzoom[2];          // zoom (vertical)
EXTERN d_complex_t  *Near2dEx, *Near2dEy, *Near2dEz;  // near2d field E
EXTERN d_complex_t  *Near2dHx, *Near2dHy, *Near2dHz;  // near2d field H

EXTERN double       Width2d, Height2d;       // window size (2D)
EXTERN double       Fontsize2d;              // font size (2D)

#ifdef __cplusplus
}
#endif

#endif  // _OBPM_H_
