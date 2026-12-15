/*
 *  Copyright (c) 2015 Thierry Leconte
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

#ifndef acarsdec_h
#define acarsdec_h

#include <stdint.h>
#include <stdbool.h>
#include <sys/time.h>
#include <time.h>
#include <complex.h>
#include <stdalign.h>
#include <stddef.h>
#ifdef HAVE_LIBACARS
#include <libacars/libacars.h>
#include <libacars/reassembly.h>
#endif

#ifndef VERSION
#define ACARSDEC_VERSION "4.7"
#else
#define ACARSDEC_VERSION VERSION
#endif

#ifndef HOST_NAME_MAX
#define HOST_NAME_MAX 255
#endif

#define INTRATE 12000U	// 12kHz: ACARS is 2400Bd NRZI, AM 10kHz BW with a 1800Hz Fc, 1200Hz shift MSK.
#define DMBUFSZ	1024U

#define ARRAY_SIZE(x)	(sizeof(x) / sizeof(x[0]))

#ifdef __GNUC__
 #define likely(x)	__builtin_expect(!!(x), 1)
 #define unlikely(x)	__builtin_expect(!!(x), 0)
#else
 #define likely(x)	(x)
 #define unlikely(x)	(x)
#endif

#if defined(__GNUC__) || defined(__clang__)
 #define ASSUME_ALIGNED64(ptr) __builtin_assume_aligned((ptr), 64)
#else
 #define ASSUME_ALIGNED64(ptr) (ptr)
#endif

#define vprerr(fmt, ...)	do { if (unlikely(R.verbose)) fprintf(stderr, fmt, ## __VA_ARGS__); } while(0)

/// Helper: round byte size up to a multiple of 64 (required by C11 aligned_alloc)
#define align64_size(bytes)	(((size_t)bytes + 63U) & ~(size_t)63U)

typedef struct mskblk_s {
	struct mskblk_s *prev;
	struct timeval tv;
	float lvl, nf;
	uint8_t chn;	// there will never be 255 channels
	uint8_t txtlen;
	uint8_t err;
	uint8_t crc[2];
	union {
		struct txtdata_s {
			char mode;
			char addr[7];
			char ack;
			char label[2];
			char bid;
			char sot;
			char text[220+1+2+1];	// text + suffix + CRC + DEL (latter 2 needed for missing suffix recovery)
		} d;
		uint8_t raw[sizeof(struct txtdata_s)];
	} txt;
} msgblk_t;

#define blk_textlen(blkp)	(blkp->txtlen - offsetof(struct txtdata_s, text))

typedef struct {
	char mode;
	char addr[sizeof(((struct txtdata_s *)0)->addr)+1];	// null-terminated copy of addr
	char ack;
	char label[sizeof(((struct txtdata_s *)0)->label)+1];	// null-terminated copy of label
	char bid;
	char no[5];		// null-terminated
	char fid[7];		// null-terminated
	char sublabel[3];	// null-terminated
	char mfi[3];		// null-terminated
	char be;
	int err;
	float lvl, nf;
#ifdef HAVE_LIBACARS
	char msn[4];		// only for libacars - null-terminated copy of msg.no[0-3]
	la_reasm_status reasm_status;
	la_proto_node *decoded_tree;
#endif
	char *txt;
} acarsmsg_t;

enum acars_state { PREKEY, SYNC, SOH1, TXT, CRC1, CRC2, END };

typedef struct {
	/* --- Cache Line 0 (0..51 bytes on 64-bit): Hot per-sample mixer & ring buffer --- */
	alignas(64) float complex *restrict filter_history;	// 8B | 4B  per-channel filter history ring buffer (shared-coefficient fine filter)
	float complex *restrict oscillator;	// 8B | 4B  integer path: scaled per-interval local INTRATE oscillator
	float complex mix_phase;		// 8B	    arbitrary-rate SDR NCO state (global phase, renormalized periodically)
	float complex mix_step;			// 8B	    arbitrary-rate SDR NCO increment
	float complex interval_corr;		// 8B	    integer path: phase correction for the older history segment
	unsigned int filter_hist_idx;		// 4B	    filter history write index
	float mix_scale;			// 4B	    arbitrary-rate SDR NCO scale factor (for renormalization)
	unsigned int Fr;			// 4B	    channel frequency (in Hz) (cold metadata tucked into Line 0's remaining 16B)
	uint8_t chn;				// 1B	    channel number
						// -> 53 | 45 bytes total

	/* --- Cache Line 1 (64..127 bytes on 64-bit): 12 kHz MSK demod & packet state --- */
	alignas(64) float *restrict dm_buffer;		// 8B | 4B  INTRATE-sampled signal magnitude buffer
	float complex *restrict inb;		// 8B | 4B  oversampled bit circular buffe
	msgblk_t *blk;				// 8B | 4B
	float MskPhi;				// 4B	    MSK oscillator phase
	float MskDphi;				// 4B	    MSK oscillator phase offset
	float MskDf;				// 4B	    MSK oscillator phase offset integral
	float MskMag;				// 4B	    signal magnitude moving average
	float MskPwr;				// 4B	    signal power moving average (average of magnitude squared)
	float MskNF;				// 4B	    noise floor moving average (average of magnitude outside of msg blocks)
	float MskClk;				// 4B	    MSK bit clock
	unsigned int MskS;			// 4B	    MSK sample index
	unsigned int idx;			// 4B	    `inb` buffer index
	int8_t count;				// 1B	    counter for number of heard PREKEY sync bytes
	uint8_t outbits;			// 1B	    MSK-decoded bits buffer
	uint8_t nbits;				// 1B	    bits remaining to populate in `outbits`
	uint8_t Acarsstate;			// 1B	    (holds acars_state values) current state of the ACARS decoder state machine
} channel_t __attribute__((aligned(64)));

_Static_assert(offsetof(channel_t, dm_buffer) == 64, "dm_buffer must start at cache line boundary (offset 64)");
_Static_assert(sizeof(channel_t) == 128, "channel_t must be exactly 128 bytes (2|4 cache lines)");

typedef struct output_s {
	enum { FMT_ONELINE = 1, FMT_FULL, FMT_MONITOR, FMT_PP, FMT_NATIVE, FMT_JSON, FMT_ROUTEJSON } fmt;
	enum { DST_FILE = 1, DST_UDP, DST_MQTT } dst;
	void *params;
	void *priv;
	struct output_s *next;
} output_t;

typedef struct {
	channel_t *channels;
	unsigned int nbch;
	unsigned int rateMult;
	volatile bool running;
	bool verbose;

	// used only in output
	bool ts;		// timestamp output
	bool airflt;
	bool emptymsg;
	bool statsd;
#ifdef HAVE_LIBACARS
	bool skip_reassembly;
#endif
	int mdly;
	output_t *outputs;
	char *idstation;

	enum { IN_NONE = 0, IN_ALSA, IN_SNDFILE, IN_RTL, IN_AIR, IN_SDRPLAY, IN_SOAPY, IN_IQFILE } inmode;

	// used only during setup
	float gain;
	int ppm;
	int bias;
#ifdef WITH_SDRPLAY
	int lnaState;
	int gRdB;
#endif
	unsigned int Fc, minFc, maxFc;

#if defined(WITH_SOAPY) || defined(WITH_SDRPLAY)
	char *antenna;
#endif
} runtime_t;

extern runtime_t R;

struct params_s {
	const char *const name;
	char **valp;
};

char * parse_params(char **, struct params_s *, const int);

#endif /* acarsdec_h */
