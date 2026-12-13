/*
 *  Copyright (c) 2026 Thibaut VARENE
 *
 *
 *   This code is free software; you can redistribute it and/or modify
 *   it under the terms of the GNU Library General Public License version 2
 *   published by the Free Software Foundation.
 *
 *   This program is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU Library General Public License for more details.
 *
 *   You should have received a copy of the GNU Library General Public
 *   License along with this library; if not, write to the Free Software
 *   Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
 *
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <errno.h>
#include "acarsdec.h"
#include "lib.h"

#define ERRPFX	"ERROR: IQFILE: "
#define MAXNSAMPLES 4096


static FILE *iqfp;
static enum iqfile_format { IQ_U8, IQ_S16, IQ_F32 } iqfmt;
static unsigned int iqrate;

static void usage(void)
{
	fprintf(stderr,
		"iqfile input accepts as parameters the following coma-separated elements (in any order):\n"
		" - the 'file=' followed by a filename (mandatory),\n"
		" - the 'sr=' argument specifying the source samplerate which must be at least %d Sps (mandatory),\n"
		" - and the optional 'format=' argument, which is one of 'U8' (default), 'S16' or 'F32'.\n"
		"The center and target frequencies must also be provided on the command line.\n"
		"Best performance is obtained when using a sample rate which is a multiple of %d Sps.\n"
		"examples:\n"
		"   'file=data.raw,sr=1200000' to process unsigned 8-bit raw IQ data sampled at 1.2MSps\n"
		"   'format=S16,sr=2000000,file=data.raw' to process signed 16-bit raw IQ data sample at 2MSps\n"
		"\n",
		4*INTRATE, INTRATE);

	exit(1);
}

int initIqfile(char *optarg)
{
	char *format = NULL, *fname = NULL, *sr = NULL;
	struct params_s iqp[] = {
		{ .name = "sr", .valp = &sr, },
		{ .name = "format", .valp = &format, },
		{ .name = "file", .valp = &fname, },
	};
	char *retp;
	float scale = 127.5F;	// U8 default

	if (!strcmp("help", optarg))
		usage();

	retp = parse_params(&optarg, iqp, ARRAY_SIZE(iqp));
	if (retp) {
		fprintf(stderr, ERRPFX "invalid parameter '%s'\n", retp);
		return -1;
	}

	if (!fname) {
		fprintf(stderr, ERRPFX "missing filename\n");
		return -1;
	}

	if (!sr) {
		fprintf(stderr, ERRPFX "missing samplerate\n");
		return -1;
	}
	else {
		iqrate = strtoul(sr, &sr, 0);
		if ('\0' != *sr) {
			fprintf(stderr, ERRPFX "invalid sr value '%s'\n", sr);
			return -1;
		}
		unsigned int min_rate = min_samplerate(R.minFc, R.maxFc);
		if (iqrate < min_rate) {
			fprintf(stderr, ERRPFX "invalid sr value '%d' for the channel span and center frequency\n", iqrate);
			return -1;
		}
	}

	if (format) {
		if (!strcmp("U8", format)) {
			iqfmt = IQ_U8;
			scale = 127.5F;
		}
		else if (!strcmp("S16", format)) {
			iqfmt = IQ_S16;
			scale = 32768.0F;
		}
		else if (!strcmp("F32", format)) {
			iqfmt = IQ_F32;
			scale = 1.0F;
		}
		else {
			fprintf(stderr, ERRPFX "invalid format value '%s'\n", format);
			return -1;
		}
	}

	if (!R.Fc) {
		fprintf(stderr, ERRPFX "missing center frequency\n");
		return -1;
	}

	if (!R.minFc) {
		fprintf(stderr, ERRPFX "missing input frequencies\n");
		return -1;
	}

	iqfp = fopen(fname, "r");
	if (!iqfp) {
		fprintf(stderr, ERRPFX "could not open %s: %s\n", fname, strerror(errno));
		return 1;
	}

	return channels_init_sdr_resample(R.Fc, iqrate, scale);
}


static void process_samples(const void *buf, size_t nread)
{
	const unsigned int mult = iqrate / INTRATE;
	float complex phasors[mult];
	const uint8_t *pu8 = buf;
	const int16_t *ps16 = buf;

	if (unlikely(nread % 2)) {
		fprintf(stderr, ERRPFX "incomplete read\n");
		return;
	}

	if (IQ_F32 == iqfmt)
		return channels_mix_phasors_resample((float complex *)buf, nread/2, iqrate);

	while (nread) {
		unsigned int ind, lim = unlikely(nread / 2 < mult) ? nread / 2 : mult;
		float i, q;

		switch (iqfmt) {
			case IQ_U8:
				for (ind = 0; ind < lim; ind++) {
					i = (float)(*pu8++) - 127.5F;
					q = (float)(*pu8++) - 127.5F;
					phasors[ind] = i + q * I;
				}
				break;
			case IQ_S16:
				for (ind = 0; ind < lim; ind++) {
					i = (float)(*ps16++);
					q = (float)(*ps16++);
					phasors[ind] = i + q * I;
				}
				break;
			default:
				return;
		}

		channels_mix_phasors_resample(phasors, lim, iqrate);
		nread -= lim * 2;
	}
}

int runIqfileSample(void)
{
	size_t nread, ssize, bufsize = MAXNSAMPLES * 2;
	void *buf;

	switch (iqfmt) {
		case IQ_U8:
			ssize = sizeof(uint8_t);
			break;
		case IQ_S16:
			ssize = sizeof(int16_t);
			break;
		case IQ_F32:
			ssize = sizeof(float);
			break;
		default:
			return -1;
	}

	buf = malloc(bufsize * ssize);
	if (!buf) {
		perror(ERRPFX "runIqfileSample()");
		return -1;
	}

	do {
		nread = fread(buf, ssize, bufsize, iqfp);
		if (!nread)
			goto out;

		process_samples(buf, nread);
	} while (R.running);

out:
	free(buf);
	fclose(iqfp);
	return 0;
}
