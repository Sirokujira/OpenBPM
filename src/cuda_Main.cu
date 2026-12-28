/*
OpenBPM Version 4.2.1 (CUDA)

solver
*/

#define MAIN
#include "obpm.h"
#include "obpm_cuda.h"
#undef MAIN

#include "obpm_prototype.h"
#include "bpm/bpm_prototype.h"

static void args(int, char *[], int *, int *, int *, char [], char []);
static void error_check(int, int);

int main(int argc, char *argv[])
{
	limit_omp_spin(argv);   // OpenMP の待ち方の設定 (最初に呼ぶ)

	const char prog[] = "(CUDA)";
	const char errfmt[] = "*** file %s open error.\n";
	char str[BUFSIZ];
	int ierr = 0;
	double cpu[] = {0, 0, 0, 0, 0};
	FILE *fp_in = NULL, *fp_out = NULL, *fp_log = NULL;

	// process (MPI)
	Npx = Npy = Npz = 1;
	const int io = 1;

	// arguments
	GPU = 1;
	UM = 0;
	VECTOR = 0;
	int device = 0;
	int prompt = 0;
	int fdtd_out = 1;  // -no-fdtd-out 指定時は FDTD 形式の obpm.out (BPM ではほぼゼロの大容量) を書かない
	char fn_in[PATHSIZE] = "";
	char fn_out[PATHSIZE] = "obpm.out";
	args(argc, argv, &device, &prompt, &fdtd_out, fn_in, fn_out);
	strcpy(InputPath, fn_in);   // ripfile の相対パス解決に使用
	UniformMesh = 1;            // BPM は等間隔格子で解く

	// cpu time
	if (GPU) cudaDeviceSynchronize();
	cpu[0] = cputime();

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
	error_check(ierr, prompt);

	// open log file
	if (io) {
		if ((fp_log = fopen(FN_log, "w")) == NULL) {
			printf(errfmt, FN_log);
			ierr = 1;
		}
	}
	error_check(ierr, prompt);

	// monitor
	if (io) {
		// logo
		sprintf(str, "<<< %s %s Ver.%d.%d.%d >>>", PROGRAM, prog, VERSION_MAJOR, VERSION_MINOR, VERSION_BUILD);
		monitor1(fp_log, str);
		// mode
		sprintf(str, "process=1, vector=%s", (VECTOR ? "on" : "off"));
		monitor1(fp_log, str);
		// check GPU and show info
		info_gpu(fp_log, device, GPU, UM, prompt);
	}

	// 入力の警告 (画面には input_data が出力済み)
	if (io && (InputWarn[0] != '\0')) {
		fputs(InputWarn, fp_log);
		fflush(fp_log);
	}

	// plot geometry 3d and exit
	if (io && Plot3dGeom) {
		plot3dGeom();
		ierr = 1;
	}
	error_check(ierr, prompt);

	// setup
	setupSize(1, 1, 1, 0);
	// BPM は FDTD の時間更新を行わないため、FDTD の 3 次元配列の確保と専用のセットアップ
	// (Yee 格子の材料 ID / 分散テーブル / ABC 係数) は行わない
	memalloc_bpm();
	setup_bpm();

	// monitor
	if (io) {
		monitor2(fp_log, GPU, 1);
	}

	// cpu time
	if (GPU) cudaDeviceSynchronize();
	cpu[1] = cputime();
	double tdft = 0;

	// solve
	//solve(io, &tdft, fp_log);
	solve_bpm(io, &tdft, fp_log);

	// cpu time
	if (GPU) cudaDeviceSynchronize();
	cpu[3] = cputime();
	cpu[2] = cpu[3] - tdft;

	// output
	if (io) {
		// calculation and output
		outputChars(fp_log, fdtd_out || IPlanewave);

		// write obpm.out (OpenFDTD 形式)。BPM の結果は time_series_data.h5 にあり、
		// obpm.out は obpm_post の入力用。-no-fdtd-out 指定時はスキップする
		// (~100MB 級のほぼゼロの FDTD バイナリを書かない)。
		if (fdtd_out) {
			// output filenames
			monitor3(fp_log, FN_log, fn_out);

			if ((fp_out = fopen(fn_out, "wb")) == NULL) {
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
	}
	error_check(ierr, prompt);

	// free
	memfree1();
	memfree3();

	// cpu time
	if (GPU) cudaDeviceSynchronize();
	cpu[4] = cputime();

	if (io) {
		// cpu time
		monitor4(fp_log, cpu);

		// close log file
		if (fp_log != NULL) {
			fclose(fp_log);
		}
	}

	// prompt
	if (io && prompt) getchar();

	return 0;
}

// 値の誤り・抜け : 使い方を表示して終了する
static void bad_option(const char opt[], const char usage[])
{
	printf("*** invalid or missing value : %s\n%s\n", opt, usage);
	exit(1);
}


static void args(int argc, char *argv[],
	int *device, int *prompt, int *fdtd_out, char fn_in[], char fn_out[])
{
	const char usage[] = "Usage : obpm_cuda [-gpu|-cpu] [-hdm|-um] [-device <device>] [-no-vector|-vector] [-no-fdtd-out] [-out <outfile>] <datafile>";

	if (argc < 2) {
		printf("%s\n", usage);
		exit(0);
	}

	while (--argc) {
		++argv;
		if (!strcmp(*argv, "-gpu")) {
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
		else if (!strcmp(*argv, "-device")) {
			if ((--argc == 0) || arg_int(*++argv, device)) {
				bad_option("-device", usage);
			}
			if (*device < 0) *device = 0;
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
		else if (!strcmp(*argv, "-no-fdtd-out")) {
			*fdtd_out = 0;
		}
		else if (!strcmp(*argv, "-out")) {
			if ((--argc == 0) || arg_path(*++argv, fn_out, PATHSIZE)) {
				bad_option("-out", usage);
			}
		}
		else if (!strcmp(*argv, "--help")) {
			printf("%s\n", usage);
			exit(0);
		}
		else if (!strcmp(*argv, "--version")) {
			printf("%s Ver.%d.%d.%d\n", PROGRAM, VERSION_MAJOR, VERSION_MINOR, VERSION_BUILD);
			exit(0);
		}
		else if ((*argv)[0] == '-') {
			printf("*** warning : unknown option %s is ignored.\n", *argv);
		}
		else {
			if (arg_path(*argv, fn_in, PATHSIZE)) {
				bad_option("<datafile>", usage);
			}
		}
	}
}


// error check
static void error_check(int ierr, int prompt)
{
	if (ierr) {
		if (prompt) {
			fflush(stdout);
			getchar();
		}
		exit(1);
	}
}
