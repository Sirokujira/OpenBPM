/*
OpenBPM Version 4.2.1

post process
*/

#define MAIN
#include "obpm.h"
#undef MAIN

#include "obpm_prototype.h"

static void args(int, char *[], int *, int *, char [], char []);

int main(int argc, char *argv[])
{
	const char errfmt[] = "*** file %s open error.\n";
	FILE *fp_in = NULL, *fp_out = NULL;

	// arguments
	HTML = 0;
	int nthread = 1;
	int prompt = 0;
	char fn_in[PATHSIZE] = "";
	char fn_out[PATHSIZE] = "";
	args(argc, argv, &nthread, &prompt, fn_in, fn_out);

	// set number of threads
#ifdef _OPENMP
	omp_set_num_threads(nthread);
#endif

	// input data
	if ((fp_in = fopen(fn_in, "r")) == NULL) {
		printf(errfmt, fn_in);
		if (prompt) getchar();
		exit(1);
	}
	if (post_data(fp_in)) {
		fclose(fp_in);
		if (prompt) getchar();
		exit(1);
	}

	// read obpm.out
	const int user_out = (fn_out[0] != '\0');  // -out で指定された
	if (!user_out) strcpy(fn_out, "obpm.out");
	if ((fp_out = fopen(fn_out, "rb")) != NULL) {
		if (readout(fp_out)) {
			printf("*** invalid or truncated file : %s\n", fn_out);
			fclose(fp_out);
			if (prompt) getchar();
			exit(1);
		}
		fclose(fp_out);
	}
	else if (!user_out && bpm_results()) {
		// ソルバーに -no-fdtd-out を付けた場合 : BPM の結果だけを描画する
		printf("%s is not found. Only the BPM results are plotted.\n", fn_out);
		Piter = Pfeed = Ppoint = 0;     // 残りの FDTD 量は NFreq1 = NFreq2 = 0 なので描画されない
	}
	else {
		printf(errfmt, fn_out);
		if (prompt) getchar();
		exit(1);
	}

	// post process
	post();

	// prompt
	if (prompt) getchar();

	return 0;
}


// 値の誤り・抜け : 使い方を表示して終了する
static void bad_option(const char opt[], const char usage[])
{
	printf("*** invalid or missing value : %s\n%s\n", opt, usage);
	exit(1);
}


static void args(int argc, char *argv[],
	int *nthread, int *prompt, char fn_in[], char fn_out[])
{
	const char usage[] = "Usage : obpm_post [-n <thread>] [-html] [-out <outfile>] <datafile>";

	if (argc < 2) {
		printf("%s\n", usage);
		exit(0);
	}

	while (--argc) {
		++argv;
		if (!strcmp(*argv, "-n")) {
			if ((--argc == 0) || arg_int(*++argv, nthread)) {
				bad_option("-n", usage);
			}
			if (*nthread < 1) *nthread = 1;
		}
		else if (!strcmp(*argv, "-html")) {
			HTML = 1;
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
