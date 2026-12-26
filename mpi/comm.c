/*
comm.c (MPI)

MPI routines
*/

#ifdef _MPI
#include <mpi.h>
#endif

#include "obpm.h"
#include "obpm_prototype.h"

// initialize
void mpi_init(int argc, char **argv)
{
#ifdef _MPI
	MPI_Init(&argc, &argv);
	MPI_Comm_size(MPI_COMM_WORLD, &commSize);
	MPI_Comm_rank(MPI_COMM_WORLD, &commRank);
#else
	commSize = 1;
	commRank = 0;
	argc = argc;	// dummy
	argv = argv;	// dummy
#endif
}


// close
void mpi_close(void)
{
#ifdef _MPI
	MPI_Finalize();
#endif
}


// check error code
// mode = 0/1 : Bcast/Allreduce
void comm_check(int ierr, int mode, int prompt)
{
#ifdef _MPI
	if (commSize > 1) {
		if (mode == 0) {
			MPI_Bcast(&ierr, 1, MPI_INT, 0, MPI_COMM_WORLD);
		}
		else {
			int g_ierr;
			MPI_Allreduce(&ierr, &g_ierr, 1, MPI_INT, MPI_LOR, MPI_COMM_WORLD);
			ierr = g_ierr;
		}
	}
	if (ierr) {
		MPI_Finalize();
	}
#endif
	mode = mode;  // dummy
	if (ierr) {
		if (prompt && (commRank == 0)) {
			fflush(stdout);
			getchar();
		}
		exit(1);
	}
}


// gather string
void comm_string(const char *lstr, char *gstr)
{
#ifdef _MPI
	char buff[BUFSIZ];
	if (commRank == 0) {
		MPI_Status status;
		strcpy(gstr, lstr);
		for (int i = 1; i < commSize; i++) {
			MPI_Recv(buff, BUFSIZ, MPI_CHAR, i, 0, MPI_COMM_WORLD, &status);
			strcat(gstr, "\n");
			strcat(gstr, buff);
		}
	}
	else {
		strcpy(buff, lstr);
		MPI_Send(buff, BUFSIZ, MPI_CHAR, 0, 0, MPI_COMM_WORLD);
	}
#else
	strcpy(gstr, lstr);
#endif
}


// get cpu time [sec]
double comm_cputime(void)
{
#ifdef _MPI
	MPI_Barrier(MPI_COMM_WORLD);
	return MPI_Wtime();
#else
#ifdef _WIN32
	return (double)clock() / CLOCKS_PER_SEC;
#else
	struct timespec ts;
	clock_gettime(CLOCK_REALTIME, &ts);
	return (ts.tv_sec + (ts.tv_nsec * 1e-9));
#endif  // _WIN32
#endif  // MPI
}


// broadcast input data
void comm_broadcast(void)
{
#ifdef _MPI
	int    *i_buf = NULL;
	double *d_buf = NULL;
	char   *c_buf = NULL;
	int    i_num = 0;
	int    d_num = 0;
	int    c_num = 0;

	// variables to buffers (root only)

	if (commRank == 0) {
		// number of data
		i_num = 18 + (1 * (int)NMaterial) + (2 * (int)NGeometry);
		d_num =  6 + (8 * (int)NMaterial) + (8 * (int)NGeometry) + NFreq1 + NFreq2 + (Nx + 1) + (Ny + 1) + (Nz + 1) + Nx + Ny + Nz;
		c_num =  0;
		if (NFeed > 0) {
			i_num += 3 * NFeed;
			d_num += 5 * NFeed;
			c_num += 1 * NFeed;
		}
		if (IPlanewave) {
			d_num += 13;
		}
		if (NPoint > 0) {
			i_num += 3 * (NPoint + 2);
			d_num += 3 * (NPoint + 2);
			c_num += 1 * (NPoint + 2);
		}
		if (NInductor > 0) {
			i_num += 3 * NInductor;
			d_num += 6 * NInductor;
			c_num += 1 * NInductor;
		}

		// alloc
		i_buf = (int *)   malloc(i_num * sizeof(int));
		d_buf = (double *)malloc(d_num * sizeof(double));
		c_buf = (char *)  malloc(c_num * sizeof(char));

		int i_id = 0;
		int d_id = 0;
		int c_id = 0;

		i_buf[i_id++] = Nx;
		i_buf[i_id++] = Ny;
		i_buf[i_id++] = Nz;
		i_buf[i_id++] = (int)NMaterial;
		i_buf[i_id++] = (int)NGeometry;
		i_buf[i_id++] = NFeed;
		i_buf[i_id++] = IPlanewave;
		i_buf[i_id++] = iABC;
		i_buf[i_id++] = cPML.l;
		i_buf[i_id++] = PBCx;
		i_buf[i_id++] = PBCy;
		i_buf[i_id++] = PBCz;
		i_buf[i_id++] = NFreq1;
		i_buf[i_id++] = NFreq2;
		i_buf[i_id++] = Solver.maxiter;
		i_buf[i_id++] = Solver.nout;
		i_buf[i_id++] = NPoint;
		i_buf[i_id++] = NInductor;

		d_buf[d_id++] = rFeed;
		d_buf[d_id++] = cPML.m;
		d_buf[d_id++] = cPML.r0;
		d_buf[d_id++] = Solver.converg;
		d_buf[d_id++] = Dt;
		d_buf[d_id++] = Tw;

		for (int i = 0; i <= Nx; i++) {
			d_buf[d_id++] = Xn[i];
		}
		for (int j = 0; j <= Ny; j++) {
			d_buf[d_id++] = Yn[j];
		}
		for (int k = 0; k <= Nz; k++) {
			d_buf[d_id++] = Zn[k];
		}

		for (int i = 0; i < Nx; i++) {
			d_buf[d_id++] = Xc[i];
		}
		for (int j = 0; j < Ny; j++) {
			d_buf[d_id++] = Yc[j];
		}
		for (int k = 0; k < Nz; k++) {
			d_buf[d_id++] = Zc[k];
		}

		for (int n = 0; n < NMaterial; n++) {
			i_buf[i_id++] = Material[n].type;
			d_buf[d_id++] = Material[n].epsr;
			d_buf[d_id++] = Material[n].esgm;
			d_buf[d_id++] = Material[n].amur;
			d_buf[d_id++] = Material[n].msgm;
			d_buf[d_id++] = Material[n].einf;
			d_buf[d_id++] = Material[n].ae;
			d_buf[d_id++] = Material[n].be;
			d_buf[d_id++] = Material[n].ce;
		}

		for (int n = 0; n < NGeometry; n++) {
			i_buf[i_id++] = (int)Geometry[n].m;
			i_buf[i_id++] = Geometry[n].shape;
			for (int i = 0; i < 8; i++) {
				d_buf[d_id++] = Geometry[n].g[i];
			}
		}

		for (int n = 0; n < NFeed; n++) {
			c_buf[c_id++] = Feed[n].dir;
			i_buf[i_id++] = Feed[n].i;
			i_buf[i_id++] = Feed[n].j;
			i_buf[i_id++] = Feed[n].k;
			d_buf[d_id++] = Feed[n].volt;
			d_buf[d_id++] = Feed[n].delay;
			d_buf[d_id++] = Feed[n].dx;
			d_buf[d_id++] = Feed[n].dy;
			d_buf[d_id++] = Feed[n].dz;
		}

		if (IPlanewave) {
			for (int m = 0; m < 3; m++) {
				d_buf[d_id++] = Planewave.ei[m];
				d_buf[d_id++] = Planewave.hi[m];
				d_buf[d_id++] = Planewave.ri[m];
				d_buf[d_id++] = Planewave.r0[m];
			}
			d_buf[d_id++] = Planewave.ai;
		}

		if (NPoint > 0) {
			for (int n = 0; n < NPoint + 2; n++) {
				c_buf[c_id++] = Point[n].dir;
				i_buf[i_id++] = Point[n].i;
				i_buf[i_id++] = Point[n].j;
				i_buf[i_id++] = Point[n].k;
				d_buf[d_id++] = Point[n].dx;
				d_buf[d_id++] = Point[n].dy;
				d_buf[d_id++] = Point[n].dz;
			}
		}

		for (int n = 0; n < NInductor; n++) {
			c_buf[c_id++] = Inductor[n].dir;
			i_buf[i_id++] = Inductor[n].i;
			i_buf[i_id++] = Inductor[n].j;
			i_buf[i_id++] = Inductor[n].k;
			d_buf[d_id++] = Inductor[n].dx;
			d_buf[d_id++] = Inductor[n].dy;
			d_buf[d_id++] = Inductor[n].dz;
			d_buf[d_id++] = Inductor[n].fctr;
			d_buf[d_id++] = Inductor[n].e;
			d_buf[d_id++] = Inductor[n].esum;
		}

		for (int n = 0; n < NFreq1; n++) {
			d_buf[d_id++] = Freq1[n];
		}

		for (int n = 0; n < NFreq2; n++) {
			d_buf[d_id++] = Freq2[n];
		}

		// check
		assert(i_id == i_num);
		assert(d_id == d_num);
		assert(c_id == c_num);
	}

	// broadcast (root to non-root)

	MPI_Bcast(&i_num, 1, MPI_INT, 0, MPI_COMM_WORLD);
	MPI_Bcast(&d_num, 1, MPI_INT, 0, MPI_COMM_WORLD);
	MPI_Bcast(&c_num, 1, MPI_INT, 0, MPI_COMM_WORLD);
	//printf("%d %d %d %d %d\n", commSize, commRank, i_num, d_num, c_num); fflush(stdout);

	// alloc
	if (commRank > 0) {
		i_buf = (int *)   malloc(i_num * sizeof(int));
		d_buf = (double *)malloc(d_num * sizeof(double));
		c_buf = (char *)  malloc(c_num * sizeof(char));
	}

	MPI_Bcast(i_buf, i_num, MPI_INT,    0, MPI_COMM_WORLD);
	MPI_Bcast(d_buf, d_num, MPI_DOUBLE, 0, MPI_COMM_WORLD);
	MPI_Bcast(c_buf, c_num, MPI_CHAR,   0, MPI_COMM_WORLD);

	// buffers to variables (non-root)

	if (commRank > 0) {
		int i_id = 0;
		//int f_id = 0;
		int d_id = 0;
		int c_id = 0;

		Nx              = i_buf[i_id++];
		Ny              = i_buf[i_id++];
		Nz              = i_buf[i_id++];
		NMaterial       = i_buf[i_id++];
		NGeometry       = i_buf[i_id++];
		NFeed           = i_buf[i_id++];
		IPlanewave      = i_buf[i_id++];
		iABC            = i_buf[i_id++];
		cPML.l          = i_buf[i_id++];
		PBCx            = i_buf[i_id++];
		PBCy            = i_buf[i_id++];
		PBCz            = i_buf[i_id++];
		NFreq1          = i_buf[i_id++];
		NFreq2          = i_buf[i_id++];
		Solver.maxiter  = i_buf[i_id++];
		Solver.nout     = i_buf[i_id++];
		NPoint          = i_buf[i_id++];
		NInductor       = i_buf[i_id++];

		rFeed           = d_buf[d_id++];
		cPML.m          = d_buf[d_id++];
		cPML.r0         = d_buf[d_id++];
		Solver.converg  = d_buf[d_id++];
		Dt              = d_buf[d_id++];
		Tw              = d_buf[d_id++];

		Xn = (double *)malloc((Nx + 1) * sizeof(double));
		Yn = (double *)malloc((Ny + 1) * sizeof(double));
		Zn = (double *)malloc((Nz + 1) * sizeof(double));
		for (int i = 0; i <= Nx; i++) {
			Xn[i] = d_buf[d_id++];
		}
		for (int j = 0; j <= Ny; j++) {
			Yn[j] = d_buf[d_id++];
		}
		for (int k = 0; k <= Nz; k++) {
			Zn[k] = d_buf[d_id++];
		}

		Xc = (double *)malloc(Nx * sizeof(double));
		Yc = (double *)malloc(Ny * sizeof(double));
		Zc = (double *)malloc(Nz * sizeof(double));
		for (int i = 0; i < Nx; i++) {
			Xc[i] = d_buf[d_id++];
		}
		for (int j = 0; j < Ny; j++) {
			Yc[j] = d_buf[d_id++];
		}
		for (int k = 0; k < Nz; k++) {
			Zc[k] = d_buf[d_id++];
		}

		if (NMaterial > 0) {
			Material = (material_t *)malloc(NMaterial * sizeof(material_t));
			for (int n = 0; n < NMaterial; n++) {
				Material[n].type = i_buf[i_id++];
				Material[n].epsr = d_buf[d_id++];
				Material[n].esgm = d_buf[d_id++];
				Material[n].amur = d_buf[d_id++];
				Material[n].msgm = d_buf[d_id++];
				Material[n].einf = d_buf[d_id++];
				Material[n].ae   = d_buf[d_id++];
				Material[n].be   = d_buf[d_id++];
				Material[n].ce   = d_buf[d_id++];
			}
		}

		if (NGeometry > 0){
			Geometry = (geometry_t *)malloc(NGeometry * sizeof(geometry_t));
			for (int n = 0; n < NGeometry; n++) {
				Geometry[n].m     = (id_t)i_buf[i_id++];
				Geometry[n].shape = i_buf[i_id++];
				for (int i = 0; i < 8; i++) {
					Geometry[n].g[i] = d_buf[d_id++];
				}
			}
		}

		if (NFeed > 0) {
			Feed = (feed_t *)malloc(NFeed * sizeof(feed_t));
			for (int n = 0; n < NFeed; n++) {
				Feed[n].dir   = c_buf[c_id++];
				Feed[n].i     = i_buf[i_id++];
				Feed[n].j     = i_buf[i_id++];
				Feed[n].k     = i_buf[i_id++];
				Feed[n].volt  = d_buf[d_id++];
				Feed[n].delay = d_buf[d_id++];
				Feed[n].dx    = d_buf[d_id++];
				Feed[n].dy    = d_buf[d_id++];
				Feed[n].dz    = d_buf[d_id++];
			}
		}

		if (IPlanewave) {
			for (int m = 0; m < 3; m++) {
				Planewave.ei[m] = d_buf[d_id++];
				Planewave.hi[m] = d_buf[d_id++];
				Planewave.ri[m] = d_buf[d_id++];
				Planewave.r0[m] = d_buf[d_id++];
			}
			Planewave.ai = d_buf[d_id++];
		}

		if (NPoint > 0) {
			Point = (point_t *)malloc((NPoint + 2) * sizeof(point_t));
			for (int n = 0; n < NPoint + 2; n++) {
				Point[n].dir = c_buf[c_id++];
				Point[n].i   = i_buf[i_id++];
				Point[n].j   = i_buf[i_id++];
				Point[n].k   = i_buf[i_id++];
				Point[n].dx  = d_buf[d_id++];
				Point[n].dy  = d_buf[d_id++];
				Point[n].dz  = d_buf[d_id++];
			}
		}

		if (NInductor > 0) {
			Inductor = (inductor_t *)malloc(NInductor * sizeof(inductor_t));
			for (int n = 0; n < NInductor; n++) {
				Inductor[n].dir  = c_buf[c_id++];
				Inductor[n].i    = i_buf[i_id++];
				Inductor[n].j    = i_buf[i_id++];
				Inductor[n].k    = i_buf[i_id++];
				Inductor[n].dx   = d_buf[d_id++];
				Inductor[n].dy   = d_buf[d_id++];
				Inductor[n].dz   = d_buf[d_id++];
				Inductor[n].fctr = d_buf[d_id++];
				Inductor[n].e    = d_buf[d_id++];
				Inductor[n].esum = d_buf[d_id++];
			}
		}

		if (NFreq1 > 0) {
			Freq1 = (double *)malloc(NFreq1 * sizeof(double));
			for (int n = 0; n < NFreq1; n++) {
				Freq1[n] = d_buf[d_id++];
			}
		}

		if (NFreq2 > 0) {
			Freq2 = (double *)malloc(NFreq2 * sizeof(double));
			for (int n = 0; n < NFreq2; n++) {
				Freq2[n] = d_buf[d_id++];
			}
		}

		// check
		assert(i_id == i_num);
		assert(d_id == d_num);
		assert(c_id == c_num);
	}

	// free
	free(i_buf);
	free(d_buf);
	free(c_buf);

	// debug
	//printf("%d %d %d %d\n", commSize, commRank, iSIMD, nThread);
	//printf("%d %d %d %d %d %d %d\n", Nx, Ny, Nz, NI, NJ, N0, NN);
	//printf("%d %d %d\n", NMaterial, NGeometry, NFeed);
	//printf("%d %d %e\n", Solver.maxiter, Solver.nout, Solver.converg);
	//for (int i = 0; i <= Nx; i++) printf("%d Xn[%d]=%.5f\n", commRank, i, Xn[i] * 1e3);
	//for (int j = 0; j <= Ny; j++) printf("%d Yn[%d]=%.5f\n", commRank, j, Yn[j] * 1e3);
	//for (int k = 0; k <= Nz; k++) printf("%d Zn[%d]=%.5f\n", commRank, k, Zn[k] * 1e3);
	//for (int n = 0; n < NMaterial; n++) printf("%d %d %e %e %e %e\n", commRank, n, Material[n].epsr, Material[n].esgm, Material[n].amur, Material[n].msgm);
	//for (int n = 0; n < NGeometry; n++) printf("%d %d %d %e %e %e %e %e %e\n", commRank, n, Geometry[n].m, Geometry[n].g[0], Geometry[n].g[1], Geometry[n].g[2], Geometry[n].g[3], Geometry[n].g[4], Geometry[n].g[5]);
	//for (int n = 0; n < NFeed; n++) printf("%d %d %c %d %d %d %e\n", commRank, n, Feed[n].dir, Feed[n].i, Feed[n].j, Feed[n].k, Feed[n].volt);
	//for (int n = 0; n < NFreq1; n++) printf("%d %d %e\n", commRank, n, Freq1[n]);
	//for (int n = 0; n < NFreq2; n++) printf("%d %d %e\n", commRank, n, Freq2[n]);
	//for (int n = 0; n < NPoint + 2; n++) printf("%d %d %c %d %d %d\n", commRank, n, Point[n].dir, Point[n].i, Point[n].j, Point[n].k);
	//for (int n = 0; n < NInductor; n++) printf("%d %d %c %d %d %d %e\n", commRank, n, Inductor[n].dir, Inductor[n].i, Inductor[n].j, Inductor[n].k, Inductor[n].fctr);
	fflush(stdout);

#endif
}


// allreduce average
void comm_average(double fsum[])
{
#ifdef _MPI
	double ftmp[2];

	MPI_Allreduce(fsum, ftmp, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	fsum[0] = ftmp[0];
	fsum[1] = ftmp[1];
#else
	fsum = fsum;	// dummy
#endif
}


// send feed waveform to root process
void comm_feed(void)
{
#ifdef _MPI
	MPI_Status status;

	const int count = Solver.maxiter + 1;
	for (int n = 0; n < NFeed; n++) {
		const int i = Feed[n].i;
		const int j = Feed[n].j;
		const int k = Feed[n].k;
		//printf("%d %d %d\n", i, j, k); fflush(stdout);
		//printf("%d %d\n", commRank, comm_inproc(i, j, k)); fflush(stdout);
		// non-root only
		if      ((commRank == 0) && !comm_inproc(i, j, k)) {
			MPI_Recv(&VFeed[n * count], count, MPI_DOUBLE, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
			MPI_Recv(&IFeed[n * count], count, MPI_DOUBLE, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
		}
		else if ((commRank  > 0) &&  comm_inproc(i, j, k)) {
			MPI_Send(&VFeed[n * count], count, MPI_DOUBLE, 0,              0, MPI_COMM_WORLD);
			MPI_Send(&IFeed[n * count], count, MPI_DOUBLE, 0,              0, MPI_COMM_WORLD);
		}
		MPI_Barrier(MPI_COMM_WORLD);
	}
#endif
}


// send point waveform to root process
void comm_point(void)
{
#ifdef _MPI
	MPI_Status status;

	if (NPoint <= 0) return;

	const int count = Solver.maxiter + 1;
	for (int n = 0; n < NPoint + 2; n++) {
		const int i = Point[n].i;
		const int j = Point[n].j;
		const int k = Point[n].k;
		// non-root only
		if      ((commRank == 0) && !comm_inproc(i, j, k)) {
			MPI_Recv(&VPoint[n * count], count, MPI_DOUBLE, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
		}
		else if ((commRank  > 0) &&  comm_inproc(i, j, k)) {
			MPI_Send(&VPoint[n * count], count, MPI_DOUBLE, 0,              0, MPI_COMM_WORLD);
		}
		MPI_Barrier(MPI_COMM_WORLD);
	}
#endif
}


#ifdef _MPI
// 自ランクが担当するセルの範囲 (グローバル添字, 両端含む) と局所配列の添字パラメータ。
// 内部のランクは自分のコア [iMin, iMax-1] だけ、領域端のランクは袖 (Mur / PML) まで広げる。
// 全ランクで全体配列をちょうど 1 回ずつ覆う (mpi/solve.c の HDF5 出力と同じ分担)。
static void near3d_index(int idx[11])
{
	const int l = (iABC == 0) ? 1 : (iABC == 1) ? cPML.l : 0;
	idx[0]  = (Ipx == 0)       ? (0  - l) : iMin;
	idx[1]  = (Ipx == Npx - 1) ? (Nx + l) : (iMax - 1);
	idx[2]  = (Ipy == 0)       ? (0  - l) : jMin;
	idx[3]  = (Ipy == Npy - 1) ? (Ny + l) : (jMax - 1);
	idx[4]  = (Ipz == 0)       ? (0  - l) : kMin;
	idx[5]  = (Ipz == Npz - 1) ? (Nz + l) : (kMax - 1);
	idx[6]  = (int)Ni;
	idx[7]  = (int)Nj;
	idx[8]  = (int)Nk;
	idx[9]  = (int)N0;
	idx[10] = (int)NN;
}

// 担当範囲を局所配列 src から全体配列 dst へコピーする (Ni, Nj, Nk, N0 は全体側の値)
static void near3d_copy(const int idx[11], const float *src, float *dst)
{
	for (int i = idx[0]; i <= idx[1]; i++) {
	for (int j = idx[2]; j <= idx[3]; j++) {
	for (int k = idx[4]; k <= idx[5]; k++) {
		const int64_t l_n = ((int64_t)idx[6] * i) + ((int64_t)idx[7] * j) + ((int64_t)idx[8] * k) + idx[9];
		dst[NA(i, j, k)] = src[l_n];
	}
	}
	}
}
#endif


// send near3d data to root process
//
// 1 つのセルを複数のランクが書いてはいけない。袖の H は隣のランクが計算しておらず 0 のことが
// あり、後から届いたランクが正しい値を上書きする (2x2x2 分割で領域内部の H が 0 になった)。
void comm_near3d(void)
{
#ifdef _MPI
	const int tag = 0;
	int idx[11];

	if ((NN <= 0) || (NFreq2 <= 0)) return;

	near3d_index(idx);

	const int64_t l_NN = NN;
	float *local[12] = {cEx_r, cEx_i, cEy_r, cEy_i, cEz_r, cEz_i,
	                    cHx_r, cHx_i, cHy_r, cHy_i, cHz_r, cHz_i};

	// root
	if (commRank == 0) {
		float **global[12] = {&g_cEx_r, &g_cEx_i, &g_cEy_r, &g_cEy_i, &g_cEz_r, &g_cEz_i,
		                      &g_cHx_r, &g_cHx_i, &g_cHy_r, &g_cHy_i, &g_cHz_r, &g_cHz_i};

		// new global index (Ni, Nj, Nk, N0, NN)
		setupSize(1, 1, 1, 0);

		// alloc global array and self copy
		for (int c = 0; c < 12; c++) {
			*global[c] = (float *)calloc((size_t)(NN * NFreq2), sizeof(float));
			for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
				near3d_copy(idx, &local[c][ifreq * l_NN], &(*global[c])[ifreq * NN]);
			}
		}

		// receive from the other processes
		for (int irank = 1; irank < commSize; irank++) {
			MPI_Recv(idx, 11, MPI_INT, irank, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
			float *rbuf = (float *)malloc((size_t)idx[10] * sizeof(float));
			for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
				for (int c = 0; c < 12; c++) {
					MPI_Recv(rbuf, idx[10], MPI_FLOAT, irank, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
					near3d_copy(idx, rbuf, &(*global[c])[ifreq * NN]);
				}
			}
			free(rbuf);
		}
	}

	// non-root : send to root
	else {
		assert(idx[10] > 0);
		MPI_Send(idx, 11, MPI_INT, 0, tag, MPI_COMM_WORLD);
		for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
			for (int c = 0; c < 12; c++) {
				MPI_Send(&local[c][ifreq * l_NN], idx[10], MPI_FLOAT, 0, tag, MPI_COMM_WORLD);
			}
		}
	}

	// copy pointer : global -> root
	if (commRank == 0) {
		free(cEx_r);
		free(cEx_i);
		free(cEy_r);
		free(cEy_i);
		free(cEz_r);
		free(cEz_i);
		free(cHx_r);
		free(cHx_i);
		free(cHy_r);
		free(cHy_i);
		free(cHz_r);
		free(cHz_i);

		cEx_r = g_cEx_r;
		cEx_i = g_cEx_i;
		cEy_r = g_cEy_r;
		cEy_i = g_cEy_i;
		cEz_r = g_cEz_r;
		cEz_i = g_cEz_i;
		cHx_r = g_cHx_r;
		cHx_i = g_cHx_i;
		cHy_r = g_cHy_r;
		cHy_i = g_cHy_i;
		cHz_r = g_cHz_r;
		cHz_i = g_cHz_i;
	}
	//printf("%d %d\n", commSize, commRank); fflush(stdout);
#endif
}


// my rank include index (i, j, k) ?
int comm_inproc(int i, int j, int k)
{
#ifdef _MPI
	const int b = (iMin <= i) && (i < iMax)
               && (jMin <= j) && (j < jMax)
               && (kMin <= k) && (k < kMax);
	return b || ((commRank == commSize - 1) && ((i == Nx) || (j == Ny) || (k == Nz)));
#else
	return i && j && k;  // dummy
#endif
}
