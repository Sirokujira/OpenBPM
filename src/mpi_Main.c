/*
OpenBPM Version 4.2.1 (CPU + MPI + OpenMP)

solver
*/

#define MAIN
#include "obpm.h"
#undef MAIN

#include "obpm_prototype.h"

static void args(int, char *[], int *, int *, char [], char []);

int main(int argc, char *argv[])
{
	const char prog[] = "(CPU+MPI+OpenMP)";
	const char errfmt[] = "*** file %s open error.\n";
	char str[BUFSIZ];
	int ierr = 0;
	double cpu[] = {0, 0, 0, 0, 0};
	FILE *fp_in = NULL, *fp_out = NULL, *fp_log = NULL;

	// initialize MPI
	mpi_init(argc, argv);
	const int io = !commRank;

	// arguments
	Npx = Npy = Npz = 1;
	VECTOR = 0;
	int nthread = 1;
	int prompt = 0;
	char fn_in[PATHSIZE] = "";
	char fn_out[PATHSIZE] = "obpm.out";
	args(argc, argv, &nthread, &prompt, fn_in, fn_out);

	// set number of threads
#ifdef _OPENMP
	omp_set_num_threads(nthread);
#endif

	// cpu time
	cpu[0] = comm_cputime();

	// input data
	if (io) {
		if ((fp_in = fopen(fn_in, "r")) == NULL) {
			printf(errfmt, fn_in);
			ierr = 1;
		}
		if (!ierr) {
			ierr = input_data(fp_in);
			fclose(fp_in);
		}
	}
	comm_check(ierr, 0, prompt);

	// open log file
	if (io) {
		if ((fp_log = fopen(FN_log, "w")) == NULL) {
			printf(errfmt, FN_log);
			ierr = 1;
		}
	}
	comm_check(ierr, 0, prompt);

	// monitor
	if (io) {
		// logo
		sprintf(str, "<<< %s %s Ver.%d.%d.%d >>>", PROGRAM, prog, VERSION_MAJOR, VERSION_MINOR, VERSION_BUILD);
		monitor1(fp_log, str);
		// process and thread
		sprintf(str, "CPU, process=%dx%dx%d=%d, thread=%d, vector=%s", Npx, Npy, Npz, commSize, nthread, (VECTOR ? "on" : "off"));
		monitor1(fp_log, str);
	}

	// plot geometry 3d and exit
	if (io && Plot3dGeom) {
		plot3dGeom();
		ierr = 1;
	}
	comm_check(ierr, 0, prompt);

	// broadcast (MPI)
	if (commSize > 1) {
		comm_broadcast();
	}

	// setup
	setupSize(Npx, Npy, Npz, commRank);
	setupABCsize();
	memalloc1();
	memalloc2();
	memalloc3();
	setup();

	// monitor
	if (io) {
		monitor2(fp_log, 0, commSize);
	}

	// cpu time
	cpu[1] = comm_cputime();
	double tdft = 0;

	// solve
	solve(io, &tdft, fp_log);

	// cpu time
	cpu[3] = comm_cputime();
	cpu[2] = cpu[3] - tdft;

	// output
	if (io) {
		// calculation and output
		outputChars(fp_log, 1);
		ierr = outputSurface();

		// output filenames
		monitor3(fp_log, FN_log, fn_out);

		// write obpm.out
		if (!ierr && ((fp_out = fopen(fn_out, "wb")) == NULL)) {
			printf(errfmt, fn_out);
			ierr = 1;
		}
		if (!ierr) {
			writeout(fp_out);
			const int werr = ferror(fp_out);
			if ((fclose(fp_out) != 0) || werr) {   // ディスクの空き不足など
				printf("*** file %s write error.\n", fn_out);
				ierr = 1;
			}
		}
	}
	comm_check(ierr, 0, prompt);

	// free
	memfree1();
	memfree3();

	// cpu time
	cpu[4] = comm_cputime();

	if (io) {
		// cpu time
		monitor4(fp_log, cpu);

		// close log file
		if (fp_log != NULL) {
			fclose(fp_log);
		}
	}

	// finalize MPI
	mpi_close();

	// prompt
	if (io && prompt) getchar();

	return 0;
}


// 値の誤り・抜け : 使い方を表示して終了する
static void bad_option(const char opt[], const char usage[])
{
	if (commRank == 0) {
		printf("*** invalid or missing value : %s\n%s\n", opt, usage);
	}
	mpi_close();
	exit(1);
}


static void args(int argc, char *argv[],
	int *nthread, int *prompt, char fn_in[], char fn_out[])
{
	const char usage[] = "Usage : mpiexec -n <process> obpm_mpi [-p <x> <y> <z>] [-n <thread>] [-no-vector|-vector] [-out <outfile>] <datafile>";

	if (argc < 2) {
		if (commRank == 0) {
			printf("%s\n", usage);
		}
		mpi_close();
		exit(0);
	}

	int region = 0;  // -p の指定あり
	while (--argc) {
		++argv;
		if (!strcmp(*argv, "-n")) {
			if ((--argc == 0) || arg_int(*++argv, nthread)) {
				bad_option("-n", usage);
			}
			if (*nthread < 1) *nthread = 1;
		}
		else if (!strcmp(*argv, "-p")) {
			if ((argc < 4) || arg_int(argv[1], &Npx) || arg_int(argv[2], &Npy) || arg_int(argv[3], &Npz)) {
				bad_option("-p", usage);
			}
			argc -= 3;
			argv += 3;
			region = 1;
		}
		else if (!strcmp(*argv, "-no-vector")) {
			VECTOR = 0;
		}
		else if (!strcmp(*argv, "-vector")) {
			VECTOR = 1;
		}
		else if (!strcmp(*argv, "-prompt")) {
			*prompt = 1;
		}
		else if (!strcmp(*argv, "-out")) {
			if ((--argc == 0) || arg_path(*++argv, fn_out, PATHSIZE)) {
				bad_option("-out", usage);
			}
		}
		else if (!strcmp(*argv, "--help")) {
			if (commRank == 0) {
				printf("%s\n", usage);
			}
			mpi_close();
			exit(0);
		}
		else if (!strcmp(*argv, "--version")) {
			if (commRank == 0) {
				printf("%s Ver.%d.%d.%d\n", PROGRAM, VERSION_MAJOR, VERSION_MINOR, VERSION_BUILD);
			}
			mpi_close();
			exit(0);
		}
		else if ((*argv)[0] == '-') {
			if (commRank == 0) printf("*** warning : unknown option %s is ignored.\n", *argv);
		}
		else {
			if (arg_path(*argv, fn_in, PATHSIZE)) {
				bad_option("<datafile>", usage);
			}
		}
	}

	// check region
	if ((Npx < 1) || (Npy < 1) || (Npz < 1) || (Npx > commSize) || (Npy > commSize) || (Npz > commSize)
	 || ((int64_t)Npx * Npy * Npz != commSize)) {
		if (region && (commRank == 0)) {
			printf("*** warning : -p %d %d %d does not match %d process(es). -p %d 1 1 is used.\n",
				Npx, Npy, Npz, commSize, commSize);
		}
		Npx = commSize;
		Npy = 1;
		Npz = 1;
	}
}
