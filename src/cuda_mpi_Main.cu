/*
OpenBPM Version 4.2.1 (CUDA + MPI)

solver
*/

#define MAIN
#include "obpm.h"
#include "obpm_cuda.h"
#undef MAIN

#include "obpm_prototype.h"

#define MAXHOST 256   // -hosts の上限

static void args(int, char *[], int *, int [], int *, char [], char []);

int main(int argc, char *argv[])
{
	const char prog[] = "(CUDA+MPI)";
	const char errfmt[] = "*** file %s open error.\n";
	char str[BUFSIZ];
	int ierr = 0;
	double cpu[] = {0, 0, 0, 0, 0};
	FILE *fp_in = NULL, *fp_out = NULL, *fp_log = NULL;

	// initialize MPI
	mpi_init(argc, argv);
	const int io = !commRank;

	// arguments
	GPU = 1;
	UM = 0;
	VECTOR = 0;
	Npx = Npy = Npz = 1;
	int prompt = 0;
	int nhost = 0;
	int ndevice[MAXHOST];
	char fn_in[PATHSIZE] = "";
	char fn_out[PATHSIZE] = "obpm.out";
	args(argc, argv, &nhost, ndevice, &prompt, fn_in, fn_out);

	// cpu time
	if (GPU) cudaDeviceSynchronize();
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
		// process
		sprintf(str, "GPU, process=%dx%dx%d=%d, vector=%s", Npx, Npy, Npz, commSize, (VECTOR ? "on" : "off"));
		monitor1(fp_log, str);
	}
	// check GPU and show info
	info_gpu_mpi(fp_log, nhost, ndevice, GPU, UM, commSize, commRank, prompt);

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
	memalloc2_gpu();
	memalloc3_gpu();
	setup();

	// monitor
	if (io) {
		monitor2(fp_log, GPU, commSize);
	}
	// cpu time
	if (GPU) cudaDeviceSynchronize();
	cpu[1] = comm_cputime();
	double tdft = 0;

	// solve
	solve(io, &tdft, fp_log);

	// cpu time
	if (GPU) cudaDeviceSynchronize();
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
	if (GPU) cudaDeviceSynchronize();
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
	int *nhost, int ndevice[], int *prompt, char fn_in[], char fn_out[])
{
	const char usage[] = "Usage : mpiexec -n <process> obpm_cuda_mpi [-gpu|-cpu] [-hdm|-um] [-p <x> <y> <z>] [-no-vector|-vector] [-out <outfile>] <datafile>";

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
		if (!strcmp(*argv, "-hosts")) {
			if ((--argc == 0) || arg_int(*++argv, nhost) || (*nhost > MAXHOST)) {
				bad_option("-hosts", usage);
			}
			if (*nhost < 1) *nhost = 1;
			for (int ihost = 0; ihost < *nhost; ihost++) {
				if ((--argc == 0) || arg_int(*++argv, &ndevice[ihost])) {
					bad_option("-hosts", usage);
				}
			}
		}
		else if (!strcmp(*argv, "-gpu")) {
			GPU = 1;
		}
		else if (!strcmp(*argv, "-cpu")) {
			GPU = 0;
		}
		else if (!strcmp(*argv, "-hdm")) {
			UM = 0;
		}
		else if (!strcmp(*argv, "-um")) {
			UM = 1;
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
	//printf("%d %d %d\n", Npx, Npy, Npz);
}
