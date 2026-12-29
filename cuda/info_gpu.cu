/*
info_gpu.cu (CUDA) (OpenBPM/OpenTHFD/OpenSTF)

check GPU, set device, show info
*/

#include <stdio.h>
#include <string.h>

extern int check_gpu(int, char []);

void info_gpu(FILE *fp, int device, int gpu, int um, int prompt)
{
	if (gpu) {
		char str[BUFSIZ], msg[BUFSIZ];
		if (check_gpu(device, msg)) {
			fprintf(fp,     "%s\n", msg);
			fprintf(stdout, "%s\n", msg);
			fflush(fp);
			fflush(stdout);
			if (prompt) getchar();
			exit(1);
		}
		// str と msg が同サイズのため sprintf ではオーバーフローしうる
		snprintf(str, sizeof(str), "GPU : %s, U.M.%s, device=%d", msg, (um ? "ON" : "OFF"), device);
		fprintf(fp,     "%s\n", str);
		fprintf(stdout, "%s\n", str);
		fflush(fp);
		fflush(stdout);
	}
}
