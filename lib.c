/*
 *  Copyright (c) 2015 Thierry Leconte
 *  Copyright (c) 2024-2026 Thibaut VARENE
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
#include <math.h>
#include <complex.h>
#include <sysexits.h>
#include <err.h>

#include "acarsdec.h"
#include "lib.h"
#include "msk.h"
#if defined(DEBUG) && defined(WITH_SNDFILE)
 #include "soundfile.h"
#endif

/**
 * Interval defines how often the remixer renormalizes the channel state.
 * This prevents the complex multiplies from drifting in magnitude over
 * time. As a power of two, it allows use of a bit op rather than a modulo.
 */
#define MIX_RENORM_INTERVAL 1024U

/*
 * Fine-filter (shared-coefficient Kaiser-windowed-sinc LPF) configuration.
 * All channels share a single set of coefficients, so the fine-filter math
 * is identical per channel and there is zero per-channel coefficient overhead.
 */
/**
 * ACARSDEC_FINE_FC_HZ (6 kHz) — passband edge. The ACARS MSK signal occupies
 * ~1.2-2.4 kHz above baseband (mark tone at MSKFREQMARK 2400 Hz, space tone at
 * MSKFREQSPACE 1200 Hz, center at 1800 Hz); 6 kHz is comfortably above that and
 * well below the 25 kHz adjacent-channel spacing.
 */
#define ACARSDEC_FINE_FC_HZ 6000.0f

/**
 * ACARSDEC_FINE_BETA (5.65f) — Kaiser beta. Per the classic Kaiser rule of
 * thumb (beta = 0.1102 * (A - 8.7) for A > 50 dB), 5.653 corresponds to ~60 dB
 * window attenuation.
```
 *static double kaiser_beta(const double attenuation_db)
 {
     if (attenuation_db > 50.0)
	 return 0.1102 * (attenuation_db - 8.7);

     if (attenuation_db >= 21.0)
	 return 0.5842 * pow(attenuation_db - 21.0, 0.4)
		+ 0.07886 * (attenuation_db - 21.0);

     return 0.0;
 }
```
 */
#define ACARSDEC_FINE_BETA 5.653f

/**
 * ACARSDEC_FINE_MAX_LEN (512) — tap-count cap for the direct (full-rate) path.
 * The filter is sized at 2 taps per INTRATE interval (N = 2 * Fs / INTRATE), so
 * the cap bounds the direct path to Fs <= ~3.07 MSps (512 / 2 * 12000); higher
 * rates route to the coarse decimation stage instead, where the fine filter
 * runs at the reduced rate (<= 2 taps per interval, e.g. ~250 taps at 1.5 MSps).
 */
#define ACARSDEC_FINE_MAX_LEN 512U

/**
 * Maximum number of terms of the I0 series expansion (k = 0..ACARSDEC_I0_MAX_TERMS-1)
 * used to approximate the Kaiser window coefficient I0(arg) in
 * kaiser_filter_design(), where arg = beta * sqrt(1 - (t/center)^2) <= beta.
 * libm does not provide i0(), hence the bespoke implementation.
 * For the current beta = 5.65 (the worst case is arg = beta at t = 0) the series is fully
 * converged in double precision by k ~ 20 (terms decay by arg4/k^2 and are
 * < 1e-16 well before the cap), so 80 is a conservative upper bound.
 * Not intended to be lowered without re-checking the worst-case beta.
 */
#define ACARSDEC_I0_MAX_TERMS 80U

/*
 * Coarse-decimation configuration for high input rates.
 *
 * The fine filter (a Kaiser-windowed-sinc LPF with fc = ACARSDEC_FINE_FC_HZ)
 * is sized at 2 taps per INTRATE output interval, i.e. 2 * fs / INTRATE taps.
 * At high sample rates that length explodes (e.g. ~3330 taps at 20 MSps),
 * which is far beyond the ACARSDEC_FINE_MAX_LEN cap. For such rates the
 * phasor stream is first translated to the center of the channels of interest
 * (digital down-conversion), then passed through a shared coarse Kaiser LPF and
 * decimated to a reduced rate that only depends on the span of the channels of
 * interest (not on the center frequency), after which the normal fine filter
 * runs with a modest tap count. The coarse filter is computed once per input
 * rate at init and is shared across all channels.
 */
#define ACARSDEC_COARSE_BETA 5.653f		///< coarse filter Kaiser beta (~60dB)
#define ACARSDEC_COARSE_ATT_DB 60.0		///< coarse filter attenuation (dB)
#define ACARSDEC_COARSE_MAX_LEN 1024U		///< tap-count cap for the coarse (pre-decimation) path.
#define ACARSDEC_REDUCED_BUF_LEN 4096U		///< decimated output buffer length

/**
 * Compute a Kaiser-windowed-sinc low-pass filter (normalized to unity DC gain).
 *
 * Note: The Kaiser window needs exactly that function as the normalizing coefficient:
 * ```
 *  w(t) = I₀(β·sqrt(1 − (t/center)²)) / I₀(β)
 * ```
 * with the outer I₀(β) normalization canceling in the unity-DC-gain normalization at the end of the function.
 * The Bessel term is what's hand-computed here — u is the series sum Σ (arg²/4)^k/(k!)².
 * i0() is not available in libm.
 * @param h output buffer (at least n floats)
 * @param n number of taps
 * @param fc passband edge (Hz)
 * @param fs sample rate (Hz)
 * @param beta Kaiser beta
 */
static void kaiser_filter_design(float *restrict const h, const unsigned int n,
				 const double fc, const double fs, const double beta)
{
	const double center = (n - 1) / 2.0;
	double sum = 0.0;
	unsigned int i;

	for (i = 0; i < n; i++) {
		const double t = i - center;
		double h_i;
		/* Kaiser window */
		double u;

		if (beta == 0.0) {
			u = 1.0;
		}
		else {
			const double arg = beta * sqrt(fmax(0.0, 1.0 - (t / center) * (t / center)));
			double s = 1.0, term = 1.0;
			const double arg4 = arg * arg / 4.0;
			unsigned int k;

			for (k = 1U; k < ACARSDEC_I0_MAX_TERMS; k++) {
				term *= arg4 / (double)(k * k);
				s += term;
			}
			u = s;
		}

		if (t == 0.0)
			h_i = 2.0 * fc / fs;
		else
			h_i = sin(2.0 * M_PI * fc * t / fs) / (M_PI * t);

		h[i] = (float)(h_i * u);
		sum += h[i];
	}

	if (sum > 0.0)
		for (i = 0; i < n; i++)
			h[i] /= (float)sum;
}

/**
 * Number of taps for the fine filter at the given sample rate.
 *
 * Default is 2 taps per INTRATE output interval (2 * fs / INTRATE), which
 * keeps the filter just long enough to provide good adjacent-channel
 * rejection for the ACARS passband, at modest tap count.
 * @param fs sample rate (Hz)
 * @return number of taps
 */
static unsigned int fine_filter_length(const double fs)
{
	return (unsigned int)(2.0 * fs / (double)INTRATE);
}

/**
 * Shared fine-filter coefficients. Computed once at init.
 * ACARSDEC_FINE_MAX_LEN caps the filter length; callers must not request
 * more taps than this.
 */
static float FINE_HD[ACARSDEC_FINE_MAX_LEN];

/**
 * Shared coarse-filter coefficients. Computed once at init.
 * ACARSDEC_COARSE_MAX_LEN caps the filter length; callers must not request
 * more taps than this.
 */
static float COARSE_HD[ACARSDEC_COARSE_MAX_LEN];

/** Shared coarse-filter history ring buffer. zeroed at reset, filter ramps up from no history */
static float complex COARSE_HIST[ACARSDEC_COARSE_MAX_LEN];

static struct {
	unsigned int fine_len;		///< Fine filter length (n-taps)

	unsigned int coarse_len;	///< Coarse filter length (n-taps)
	unsigned int coarse_Df;		///< Coarse decimation factor, <=1 disables coarse stage
	unsigned int coarse_mult;	///< exact integer multiplier (!=0 if the reduced rate is an exact multiple of INTRATE)
	unsigned int coarse_hidx;	///< COARSE_HIST[] ring current index
	unsigned int coarse_dcount;	///< decimator sample index counter. Reset after each decimation pass (contrary to `ddc_count`).
	unsigned int coarse_rr;		///< Coarse pipeline effective reduced rate

	/* DDC state: the input stream is translated so the center of the channels of
	 interest sits at baseband (the coarse filter + decimator then operate on a
	 span that does not depend on the -c center frequency). Each input sample is
	 rotated by e^{+j2*pi*(Fc - span_center)*t / fs}, i.e. the baseband moves from
	 Fc towards span_center; the phase accumulator is kept normalized. */
	unsigned int ddc_count;		///< decimator sample counter (free rolling)
	float complex ddc_step;		///< ddc rotation step
	float complex ddc_rot;		///< ddc rotation phase accumulator
} FIRst;

/**
 * Build the shared fine filter for a given filter length.
 * All channels share the same coefficients.
 * @param len number of taps to build (1..ACARSDEC_FINE_MAX_LEN); a request
 * outside that range leaves the filter unbuilt and sets FIRst.fine_len to 0 (callers must check it after the call)
 * @param fs sample rate (Hz) at which the filter operates; used to compute the normalized passband edge (ACARSDEC_FINE_FC_HZ / fs)
 * @note This function returns nothing; the filter is built into the global FINE_HD and FIRst.fine_len.
 */
static void fine_filter_init(const unsigned int len, const double fs)
{
	if (!len || len > ACARSDEC_FINE_MAX_LEN) {
		FIRst.fine_len = 0;
		return;
	}

	kaiser_filter_design(FINE_HD, len, ACARSDEC_FINE_FC_HZ, fs, ACARSDEC_FINE_BETA);
	FIRst.fine_len = len;
	vprerr("fine filter: %u taps\n", len);
}

/**
 * Compute one fine filter output sample from a history ring buffer.
 * NCO version.
 * @param hist history buffer (capacity >= FIRst.fine_len)
 * @param hist_idx write index
 * @return the complex filtered output sample (the caller applies cabsf())
 */
static float complex fine_filter_output(float complex *restrict const hist, const unsigned int hist_idx)
{
	const unsigned int len = FIRst.fine_len;
	unsigned int si, pos = hist_idx;
	float complex acc = 0.0f;

	if (pos == 0)
		pos = len;
	pos--;

	/* segment 1: j = 0..pos (most recent sample backwards, no wrap) */
	for (si = 0; si <= pos; si++)			// vectorizable
		acc += hist[pos - si] * FINE_HD[si];

	/* segment 2: j = pos+1..len-1 (oldest samples, wrapping) */
	for (si = 0; si < len - 1 - pos; si++)		// vectorizable
		acc += hist[len - 1 - si] * FINE_HD[pos + 1 + si];

	return acc;
}

/**
 * Compute one fine filter output sample from a history ring buffer.
 * local oscillator table version.
 * The integer path rotates samples with a per-interval local oscillator table
 * (see channels_init_sdr) for speed. Because the history spans exactly two
 * intervals (N = 2 * multiplier), the samples of the older segment carry one
 * extra interval of rotation (exp(-j*2*pi*delta_f*multiplier/Fs)) relative to
 * the current segment. The per-channel correction factor e^{+j*theta}, theta =
 * 2*pi*delta_f/INTRATE, applied to exactly the older segment restores phase
 * continuity and the true filter response. Without it the narrowband target
 * signal cancels across interval boundaries in the FIR sum.
 * @param hist history ring buffer (capacity >= N)
 * @param hist_idx write index
 * @param corr complex correction factor for the older segment
 * @return the complex filtered output sample (the caller applies cabsf())
 */
static float complex fine_filter_output_int(float complex *restrict const hist, const unsigned int hist_idx, const float complex corr)
{
	unsigned int N = FIRst.fine_len;
	unsigned int half = N / 2U;
	unsigned int si, sh, pos = hist_idx;
	float complex S_cur = 0.0F, S_old = 0.0F;

	if (pos == 0)
		pos = N;
	pos--;

	/* segment 1: most recent `half` samples (taps [0, half)) */
	if (pos >= half) {
		for (si = 0; si < half; si++)		// vectorizable
			S_cur += hist[pos - si] * FINE_HD[si];
	} else {
		for (si = 0; si <= pos; si++)		// vectorizable
			S_cur += hist[pos - si] * FINE_HD[si];
		for (si = pos + 1; si < half; si++)	// vectorizable
			S_cur += hist[N + pos - si] * FINE_HD[si];
	}

	/* segment 2: the older `half` samples (taps [half, N)) */
	sh = (pos >= half) ? (pos - half) : (N + pos - half);
	if (sh >= half) {
		for (si = 0; si < half; si++)		// vectorizable
			S_old += hist[sh - si] * FINE_HD[half + si];
	} else {
		for (si = 0; si <= sh; si++)		// vectorizable
			S_old += hist[sh - si] * FINE_HD[half + si];
		for (si = sh + 1; si < half; si++)	// vectorizable
			S_old += hist[N + sh - si] * FINE_HD[half + si];
	}

	return S_cur + corr * S_old;
}

/**
 * Disable the coarse decimation stage (used by the feasible-rate paths).
 */
static void coarse_filter_disable(void)
{
	FIRst.coarse_Df = 1;
	FIRst.coarse_mult = 0;
	FIRst.coarse_rr = 0;
	FIRst.ddc_rot = 1.0F;
	FIRst.ddc_step = 1.0F;
	FIRst.ddc_count = 0;
}

/**
 * Reset the coarse ring buffer / decimation phase (at init time).
 */
static void coarse_filter_reset(void)
{
	FIRst.coarse_hidx = 0;
	FIRst.coarse_dcount = 0;
	memset(COARSE_HIST, 0, sizeof(COARSE_HIST));
	FIRst.ddc_rot = 1.0F;
	FIRst.ddc_count = 0;
}

/**
 * Measure the maximum magnitude response of a symmetric FIR filter over its stopband.
 * The frequency grid uses 16 points per tap, which provides good resolution of the Kaiser-window sidelobes.
 *
 * @param h filter coefficients
 * @param n number of taps
 * @param fs input sample rate (Hz)
 * @param fstop beginning of stopband (Hz)
 * @return maximum stopband magnitude (linear)
 */
static double coarse_filter_max_stopband(const float *h, const unsigned int n,
					 const double fs, const double fstop)
{
	const double nyquist = fs / 2.0;
	const unsigned int steps = 16U * n;
	const double center = (n - 1) / 2.0;
	double max_response = 0.0;
	unsigned int i, j;

	for (i = 0; i <= steps; i++) {
		const double f = fstop + (nyquist - fstop) * (double)i / (double)steps;
		double response = 0.0;

		/*
		 * The filter coefficients are real and symmetric: the linear-phase component does not affect
		 * the magnitude response, so the cosine sum is sufficient.
		 * Remove the linear-phase component by evaluating the real, zero-phase frequency response.
		 * Speed up computation by replacing the cos() with a recursive oscillator:
		 * the cos() transcendental function is then replaced by basic complex multiplies.
		 */

		// Precompute the phasor step for this frequency
		const double omega = 2.0 * M_PI * f / fs;
		double complex W_step = cexp(I * omega);
		// Start phase at the first tap (t = -center)
		double complex W = cexp(I * omega * (-center));

		for (j = 0; j < n; j++) {
			response += (double)h[j] * creal(W); // creal(W) is cos(phase)
			W *= W_step; // Rotate phasor (4 mults, 2 adds instead of cos())
			// short enough run that we don't bother with renormalization
		}

		response = fabs(response);
		if (response > max_response)
			max_response = response;
	}

	return max_response;
}

/**
 * Search for the minimum number of taps for a Kaiser-windowed low-pass FIR.
 *
 * @param fs full input rate (Hz)
 * @param fc ideal sinc cutoff (Hz) (approx -6dB passband edge)
 * @param fstop beginning of stopband (Hz) attenuation test
 * @return number of taps, or 0 if the required length exceeds the limit
 */
static unsigned int coarse_filter_length(const double fs,
					 const double fc,
					 const double fstop)
{
	const double target_att = pow(10, -ACARSDEC_COARSE_ATT_DB/20.0);
	float hbuf[ACARSDEC_COARSE_MAX_LEN];
	double dw, order, max_att = 0.0;
	unsigned int high, low = 1U, step = 1U;

	vprerr("coarse filter parameters: fs=%.fHz, fcut=%.fHz, fstop=%.fHz\n", fs, fc, fstop);
	if (fc <= 0.0 || fstop <= fc || fstop >= fs / 2.0)
		return 0;

	/*
	 * 1. Start with the standard Kaiser length approximation:
	 * N = (A - 8) / (2.285 * delta_omega)
	 * The number of coefficients is N + 1
	 */
	dw = 2.0 * M_PI * (fstop - fc) / fs;
	order = (ACARSDEC_COARSE_ATT_DB - 8.0) / (2.285 * dw);
	high = (unsigned int)ceil(order) + 1U;
	// clamp
	if (high > ACARSDEC_COARSE_MAX_LEN)
		high = ACARSDEC_COARSE_MAX_LEN;

	/* 2. Downward exponential search to find a tight lower bound near the ceiling */
	while (high > 1U) {
		unsigned int test_n = (high > step) ? (high - step) : 1U;

		kaiser_filter_design(hbuf, test_n, fc, fs, ACARSDEC_COARSE_BETA);
		max_att = coarse_filter_max_stopband(hbuf, test_n, fs, fstop);
		vprerr("e coarse filter candidate: %u taps, stopband peak %.2f dB\n",
		       test_n, 20.0 * log10(max_att > 0.0 ? max_att : 1e-30));

		if (max_att <= target_att) {	// Still meets spec; tighten upper bound
			high = test_n;
			step *= 2U;
		}
		else { 				// Spec failed; we now have a tight [low, high] window
			low = test_n + 1U;
			break;
		}
	}

	/* 3. Binary search within the localized [low, high] window */
	while (low < high) {
		unsigned int mid = low + (high - low) / 2U;

		kaiser_filter_design(hbuf, mid, fc, fs, ACARSDEC_COARSE_BETA);
		max_att = coarse_filter_max_stopband(hbuf, mid, fs, fstop);
		vprerr("b coarse filter candidate: %u taps, stopband peak %.2f dB\n",
		       mid, 20.0 * log10(max_att > 0.0 ? max_att : 1e-30));

		if (max_att <= target_att)	// Still meets spec; try fewer taps
			high = mid;
		else				// Spec failed; need more taps
			low = mid + 1U;
	}

	// if we're still clamped, we most likely haven't found a working filter
	return (high < ACARSDEC_COARSE_MAX_LEN) ? high : 0;
}

/**
 * Common per-channel state for the exact integer-rate path.
 * Allocates and builds the scaled local oscillator table and the split-segment
 * interval correction factor e^{+j*theta} applied to the older history segment
 * at emission time (see fine_filter_output_int). theta is computed
 * from delta_f/INTRATE only; Fc enters solely through correctionPhase.
 * The oscillator state is sized to the multiplier so the mix loop can use
 * stride-realigned vectorized accesses.
 * @param ch channel whose oscillator is being built
 * @param correctionPhase per-input-sample rotation angle (radians) of the local oscillator; the table holds cexpf(correctionPhase * ind * -I) / scale
 * @param multiplier number of input samples per output interval (rate / INTRATE); the oscillator table has this many entries
 * @param scale phasor scale (e.g. 1.0F for complex float32 phasors; 32768.0F for int16 phasors); the table is normalized by it
 * @return true on success, false (with perror already called) if the table could not be allocated
 */
static bool channels_init_oscillator(channel_t *ch, const float correctionPhase, const unsigned int multiplier, const float scale)
{
	unsigned int ind;

	ch->oscillator = malloc(multiplier * sizeof(*ch->oscillator));
	if (ch->oscillator == NULL) {
		perror(NULL);
		return false;
	}

	for (ind = 0; ind < multiplier; ind++)
		ch->oscillator[ind] = cexpf(correctionPhase * ind * -I) / scale;

	/* per-interval phase factor applied at emission time to the older history
	   segment (see fine_filter_output_int). theta = 2*pi*delta_f/INTRATE. */
	ch->interval_corr = cexpf(fmodf(correctionPhase * multiplier, 2.0F * M_PI) * I);

	return true;
}

/**
 * Allocate the per-channel demodulator buffer and the filter history ring buffer and reset the history index.
 * @param ch channel whose buffers are being allocated
 * @param filter_len number of entries in the filter history ring buffer
 * @return true on success, false (with perror already called) if allocation failed.
 */
static bool channels_alloc_buffers(channel_t *ch, const unsigned int filter_len)
{
	ch->dm_buffer = malloc(DMBUFSZ * sizeof(*ch->dm_buffer));
	ch->filter_history = calloc(filter_len, sizeof(*ch->filter_history));
	if (ch->dm_buffer == NULL || ch->filter_history == NULL) {
		perror(NULL);
		return false;
	}

	ch->filter_hist_idx = 0;

	return true;
}

/**
 * Common per-channel setup for the arbitrary-rate (NCO) path.
 * No oscillator table is used; a magnitude-preserving phase accumulator is
 * used instead (see channels_mix_phasors_arbitrary and the coarse fallback).
 * @param ch channel whose oscillator is being built
 * @param correctionPhase per-input-sample phase rotation angle (radians)
 * @param scale phasor scale (e.g. 1.0F for complex float32 phasors; 32768.0F for int16 phasors)
 */
static void channels_init_arbitrary_phase(channel_t *ch, const float correctionPhase, const float scale)
{
	ch->oscillator = NULL;
	ch->mix_scale = ch->mix_phase = 1.0F / scale;
	ch->mix_step = cexpf(correctionPhase * -I);
}

/**
 * Return the minimum sample rate  suitable to cover the target frequency range.
 * @param minFc lowest frequency in the range
 * @param maxFc highest frequency in the range
 * @return suitable sample rate
 */
unsigned int min_samplerate(unsigned int minFc, unsigned int maxFc)
{
	unsigned int offset = 0;

	// if we have a user-provided Fc, we need to account for its offset if any
	if (R.Fc)
		offset = abs((int)(R.Fc - ((maxFc + minFc) / 2U)));

	return ((maxFc - minFc) + 2 * offset + 4U * INTRATE);
}

/**
 * Return the minimum sample rate multiplier suitable to cover the target frequency range.
 * @param minFc lowest frequency in the range
 * @param maxFc highest frequency in the range
 * @return suitable multiplier
 */
unsigned int min_multiplier(unsigned int minFc, unsigned int maxFc)
{
	// default min multiplier - see find_centerfreq() for computation margins applied
	return (min_samplerate(minFc, maxFc) + INTRATE) / INTRATE;
}

unsigned int find_centerfreq_rate(unsigned int minFc, unsigned int maxFc, unsigned int input_rate)
{
	if (!minFc) {
		fprintf(stderr, "ERROR: need a least one input frequency\n");
		return 0;
	}

	if ((maxFc - minFc) > input_rate - 4 * INTRATE) {
		fprintf(stderr, "ERROR: input frequencies too far apart\n");
		return 0;
	}

	if (R.Fc)
		return R.Fc;

	return (maxFc + minFc) / 2U;
}

unsigned int find_centerfreq(unsigned int minFc, unsigned int maxFc, unsigned int multiplier)
{
	return (find_centerfreq_rate(minFc, maxFc, multiplier * INTRATE));
}

/**
 * Allocate and init the internal state for a high-samplerate input (the fine filter
 * would exceed ACARSDEC_FINE_MAX_LEN at the full input rate).
 *
 * The phasor stream is decimated by FIRst.coarse_Df (integer factor) with a
 * shared coarse Kaiser LPF (one filter per input rate, shared across channels),
 * then the reduced-rate pipeline runs at fs/Df, where the fine filter fits the
 * ACARSDEC_FINE_MAX_LEN cap. This keeps the per-channel FIR at 2 taps per
 * INTRATE interval (<= 250 taps) and the per-sample mixing work proportional to
 * the reduced rate, instead of the full input rate.
 *
 * The reduced rate is chosen to be an exact multiple of INTRATE when feasible
 * (scan rmult >= ceil(fs_req/INTRATE) upward for the first value whose decimation
 * factor is an exact integer >= 2): the reduced-rate pipeline then uses the
 * exact integer-rate path (local oscillator tables + split-segment correction),
 * substantially cheaper per sample than the arbitrary-rate NCO path. Falls back
 * to the minimal passband-feasible reduced rate otherwise (no exact multiple
 * with integer decimation exists, e.g. a non-multiple-of-INTRATE input rate).
 *
 * A single channel (R.minFc == R.maxFc, span == 0) is supported: the passband
 * edge then collapses to the 4*INTRATE margin around the single channel, which
 * is still well above the ACARS signal (12 kHz wide) and far below the reduced
 * Nyquist.
 *
 * @param Fc the chosen center frequency
 * @param input_rate the chosen sampling rate
 * @param scale the phasor scale (e.g. 1.0F for complex float32 phasors)
 * @return 0 on success, 1 on failure
 */
static int channels_init_sdr_coarse(const unsigned int Fc, const unsigned int input_rate, const float scale)
{
	const double fs = (double)input_rate;
	double span, span_center, fedge, fs_req, reduced = 0.0;
	unsigned int n, Df = 0, rmult = 0;

	span = (double)(R.maxFc - R.minFc);
	span_center = (double)(R.minFc + R.maxFc) / 2.0;

	/* coarse LPF passband edge: half-span + 4*INTRATE margin; the reduced rate
	 is chosen so that the passband edge sits at no more than 0.7 of the
	 reduced Nyquist (equal only when the minimum feasible rate is itself
	 the chosen one), giving the coarse filter a generous transition band
	 regardless of the Fc offset. Reduced rate depends only on the span, not on Fc. */
	fedge = span / 2.0 + 4.0 * (double)INTRATE;	// passband = span + 8*INTRATE
	fs_req = 2.0 * fedge / 0.7;

	/* Prefer a reduced rate that is an exact multiple of INTRATE (rmult *
	 INTRATE): scan rmult from the minimum satisfying the passband constraint
	 (reduced >= fs_req) upward and take the first value for which Df = fs/(rmult * INTRATE)
	 is an exact integer >= 2. This is still the most aggressive exact-integer decimation possible. */
	const unsigned int req_mult = (unsigned int)ceil(fs_req / (double)INTRATE);
	// upper bound: Df >= 2  <==>  reduced <= fs/2
	const unsigned int max_mult = (unsigned int)(fs / (2.0 * (double)INTRATE));

	for (unsigned int m = req_mult; m <= max_mult; m++) {
		const double reduced_m = (double)m * (double)INTRATE;
		const double d = fs / reduced_m;
		const double rd = floor(d + 0.5);

		if (d >= 2.0 && fabs(d - rd) < 1e-9) {
			reduced = reduced_m;
			Df = (unsigned int)rd;
			rmult = m;
			break;
		}
	}

	if (!rmult) {
		/* no exact-integer reduced rate satisfies the constraints (e.g. fs is
		 not an exact multiple of INTRATE): fall back to the minimal reduced
		 rate that satisfies the passband constraint */
		Df = (unsigned int)(fs / fs_req);
		if (Df >= 1)
			reduced = fs / (double)Df;
	}

	if (Df < 2) {
		/* no decimation possible: the caller routed here only when the fine
		 filter is infeasible, so this is a genuine failure */
		fprintf(stderr, "ERROR: coarse init: span too large for decimation (fs=%uHz span=%.0fHz)\n",
				(unsigned int)fs, span);
		return 1;
	}

	coarse_filter_reset();

	/* DDC phase accumulator: rotate by e^{+j 2*pi*(Fc - span_center)*t/fs} per
	 input sample (the baseband moves from Fc towards span_center). */
	FIRst.ddc_step = cexpf((float)(2.0 * M_PI * ((double)Fc - span_center) / fs) * I);

	/* shared coarse filter at the full input rate, cut off below the reduced-rate
	 Nyquist (passband edge at no more than 0.7 x fs'/2) so it passes the
	 ACARS span and rejects everything that would alias after the decimation.
	 The length is chosen adaptively. */
	const unsigned int coarse_len = coarse_filter_length(fs, fedge, reduced / 2.0);
	if (!coarse_len) {
		fprintf(stderr, "ERROR: coarse filter cannot achieve target stopband attenuation "
				"(fs=%.0f Hz, fc=%.0f Hz, stopband=%.0f Hz)\n", fs, fedge, reduced/2.0);
		return 1;
	}
	kaiser_filter_design(COARSE_HD, coarse_len, fedge, fs, ACARSDEC_COARSE_BETA);

	FIRst.coarse_len = coarse_len;
	FIRst.coarse_Df = Df;
	FIRst.coarse_rr = (unsigned int)reduced;
	FIRst.coarse_mult = rmult;
	vprerr("coarse filter enabled: %u taps, decimation=%u (edge fc=%.0f Hz, span=%.0f kHz, reduced=%.4f MHz, mult=%d)\n",
	       coarse_len, Df, fedge, span / 1e3, reduced / 1e6, rmult);

	// fine filter at the reduced rate
	const unsigned int fine_len = fine_filter_length(reduced);
	fine_filter_init(fine_len, reduced);
	if (FIRst.fine_len == 0) {
		fprintf(stderr, "ERROR: fine filter length out of range (reduced rate=%u)\n", (unsigned int)reduced);
		return 1;
	}

	for (n = 0; n < R.nbch; n++) {
		channel_t *ch = &R.channels[n];

		if (!channels_alloc_buffers(ch, FIRst.fine_len))
			return 1;

		// after the DDC, the span center sits at baseband: the channel offset is Fr - span_center
		float correctionPhase = (float)((float)ch->Fr - span_center) / reduced * (2.0 * M_PI);

		vprerr("#%d: Fc = %uHz, Fr = %uHz, phase = % f (%+.0fHz)\n",
		       n + 1, Fc, ch->Fr, correctionPhase, (double)ch->Fr - span_center);

		if (rmult) {
			// exact integer reduced rate: build scaled local oscillator tables
			if (!channels_init_oscillator(ch, correctionPhase, rmult, scale))
				return 1;
		}
		else {
			// arbitrary reduced rate: NCO
			channels_init_arbitrary_phase(ch, correctionPhase, 1.0F / scale);
		}
	}

	return 0;
}

/**
 * Allocate and init the internal oscillator  and filter history buffers.
 * Will automatically enable decimation and select the oscillator tables vs NCO variants as needed.
 * @param Fc the chosen center frequency
 * @param multiplier the chosen oversampling multiplier
 * @param scale the phasor scale (e.g. 1.0F for complex float32 phasors; 32768.0F for int16 phasors, ...)
 * @return 0 on success, 1 on failure
 */
static int channels_init_sdr_generic(unsigned int Fc, unsigned int input_rate, float scale)
{
	unsigned int n, mult, filter_len;
	float correctionPhase;

	if (!input_rate)
		return 1;

	coarse_filter_disable();

	filter_len = fine_filter_length((double)input_rate);

	// High input rate: decimate down first (see channels_init_sdr_coarse).
	if (filter_len > ACARSDEC_FINE_MAX_LEN)
		return channels_init_sdr_coarse(Fc, input_rate, scale);

	fine_filter_init(filter_len, (double)input_rate);
	if (FIRst.fine_len == 0) {
		fprintf(stderr, "ERROR: fine filter length out of range (input_rate=%u)\n", input_rate);
		return 1;
	}

	mult = (!(input_rate % INTRATE)) ? input_rate / INTRATE : 0;
	vprerr("init %s mode\n", mult ? "direct" : "resampling");

	for (n = 0; n < R.nbch; n++) {
		channel_t *ch = &R.channels[n];

		if (!channels_alloc_buffers(ch, FIRst.fine_len))
			return 1;

		correctionPhase = (signed)(ch->Fr - Fc) / (float)input_rate * (float)(2.0 * M_PI);
		vprerr("#%d: Fc = %uHz, Fr = %uHz, phase = % f (%+dHz)\n",
		       n+1, Fc, ch->Fr, correctionPhase, (signed)(ch->Fr - Fc));

		if (mult) {
			if (!channels_init_oscillator(ch, correctionPhase, mult, scale))
				return 1;
		}
		else
			channels_init_arbitrary_phase(ch, correctionPhase, 1.0F / scale);
	}

	return 0;
}

/**
 * Allocate and init the internal oscillator tables  and filter history buffers.
 * @param Fc the chosen center frequency
 * @param multiplier the chosen oversampling multiplier
 * @param scale the phasor scale (e.g. 1.0F for complex float32 phasors; 32768.0F for int16 phasors, ...)
 * @return 0 on success, 1 on failure
 */
int channels_init_sdr(unsigned int Fc, unsigned int multiplier, float scale)
{
	return channels_init_sdr_generic(Fc, INTRATE * multiplier, scale);
}

/**
 * Allocate and init the internal oscillators - resampling NCO version.
 * @param Fc the chosen center frequency
 * @param input_rate the chosen sampling rate
 * @param scale the phasor scale (e.g. 1.0F for complex float32 phasors; 32768.0F for int16 phasors, ...)
 * @note falls back to channels_init_sdr() if input_rate is an integer multiple of INTRATE
 */
int channels_init_sdr_resample(unsigned int Fc, unsigned int input_rate, float scale)
{
	return channels_init_sdr_generic(Fc, input_rate, scale);
}

/**
 * Compute the magnitude of the oversampled signal and update the channel buffer.
 * @param D an R.nbch-wide array of oversampled I/Q pairs (zeroed upon return)
 * @note zeroes input
 */
static void channels_push_and_demod_sample(float complex *restrict D)
{
	static unsigned int counter = 0;
	const unsigned int nbch = R.nbch;
	unsigned int n;

	// each dm_buffer sample is made of a the magnitude of a rateMult-oversampled I/Q pair.
	// dm-buffer is rateMult-downsampled
	for (n = 0; n < nbch; n++) {
		R.channels[n].dm_buffer[counter] = cabsf(D[n]);
		D[n] = 0;
	}

	if (++counter >= DMBUFSZ) {
		for (n = 0; n < nbch; n++)
			demodMSK(&R.channels[n], DMBUFSZ);
		counter = 0;

#if defined(DEBUG) && defined(WITH_SNDFILE)
		SndWrite(DMBUFSZ);
#endif
	}
}

/**
 * Integer-rate (rate = multiplier * INTRATE) mixing - internal engine behind
 * channels_mix_phasors() and the integer fallback of channels_mix_phasors_resample().
 *
 * Theory of operation: together with channels_push_and_demod_sample():
 * For each channel, rotate the oversampled full-scale input sample with the
 * per-channel local oscillator table (one complex multiply per input sample),
 * store the rotated sample into its filter history ring buffer, and emit one
 * INTRATE output per #multiplier input samples. The filter history spans exactly
 * two intervals, so the samples of the older segment carry one extra interval of
 * rotation relative to the current segment; the per-channel correction factor
 * e^{+j*theta} (theta = 2*pi*delta_f/INTRATE) applied to that segment at emission
 * time restores phase continuity and the true filter response (see fine_filter_output_int).
 *
 * The loop is organized as a realign-to-stride prologue followed by a vectorized
 * main loop: a static `ind` tracks the position within the current interval,
 * the prologue processes any unaligned head one sample at a time so the phasor
 * buffer and the per-channel oscillator table start in stride, and the main loop then
 * processes multiplier-sized chunks with a contiguous inner loop that the compiler can
 * vectorize. A partial chunk leaves `ind` set for the next call.
 *
 * @param phasors An array of input I/Q samples
 * @param len The number of complex samples in the array; the caller's phasor
 * stream may be delivered in partial chunks of any size (including 0)
 * @param multiplier integer oversampling factor
 */
static void channels_mix_phasors_direct(const float complex *restrict phasors, unsigned int len, const unsigned int multiplier)
{
	static unsigned int ind = 0;
	static float complex *restrict D = NULL;
	const unsigned int nbch = R.nbch;
	const unsigned int N = FIRst.fine_len;
	unsigned int n, k = 0;

	if (unlikely(!len))
		return;

	if (unlikely(!D)) {
		D = calloc(nbch, sizeof(*D));
		if (!D)
			err(EX_OSERR, NULL);
	}

	// realign to multiplier stride if necessary
	if (unlikely(ind)) {
		for (k = 0; ind < multiplier && k < len; k++, ind++) {
			for (n = 0; n < nbch; n++) {
				channel_t *ch = &R.channels[n];
				ch->filter_history[ch->filter_hist_idx++] = phasors[k] * ch->oscillator[ind];
				if (ch->filter_hist_idx >= N)
					ch->filter_hist_idx = 0;
			}
		}
		if (likely(multiplier == ind)) {
			/* a full interval completed in the prologue -> emit */
			for (n = 0; n < nbch; n++) {
				channel_t *ch = &R.channels[n];
				D[n] = fine_filter_output_int(ch->filter_history, ch->filter_hist_idx, ch->interval_corr);
			}
			channels_push_and_demod_sample(D);
			ind = 0;
		}
	}

	len -= k;
	phasors += k;

	// here either (ind==0 and len>=0) or len==0

	// then use a vectorizable loops for the remainder of the buffer
	while (len) {
		unsigned int lim = unlikely(len < multiplier) ? len : multiplier;	// process multiplier-sized chunks
		unsigned int k2;

		for (n = 0; n < nbch; n++) {
			channel_t *ch = &R.channels[n];
			float complex *restrict hist = ch->filter_history;
			const float complex *restrict osc = ch->oscillator;
			unsigned int pos = ch->filter_hist_idx;

			if (pos + lim <= N) {
				for (k2 = 0; k2 < lim; k2++)		// vectorizable
					hist[pos + k2] = phasors[k2] * osc[k2];
				pos += lim;
			}
			else {
				unsigned int first = N - pos;

				for (k2 = 0; k2 < first; k2++)		// vectorizable
					hist[pos + k2] = phasors[k2] * osc[k2];
				for (; k2 < lim; k2++)			// vectorizable
					hist[k2 - first] = phasors[k2] * osc[k2];
				pos = lim - first;
			}
			ch->filter_hist_idx = pos;
		}

		if (likely(multiplier == lim)) {
			/* a full interval completed -> emit */
			for (n = 0; n < nbch; n++) {
				channel_t *ch = &R.channels[n];
				D[n] = fine_filter_output_int(ch->filter_history, ch->filter_hist_idx, ch->interval_corr);
			}
			channels_push_and_demod_sample(D);
		}
		else	// partial write
			ind = lim;

		len -= lim;
		phasors += lim;
	}
}

/**
 * This function handles sample rates that are not clean integer multiples
 * of INTRATE. It breaks out the mixer phase and INTRATE output timing
 * explicitly. Similar to the channels_mix_phasors function, once enough
 * data has been processed, the samples are sent to the push and demod function.
 *
 * The mix_phase is periodically renormalized to prevent small floating
 * point errors from building up and destroying the signal.
 *
 * In plain terms, it takes the channel to baseband, one input sample at
 * a time. While doing that, enough shifted samples are added to produce
 * a single output sample at the decoder rate, then passed to the demod, which
 * stores magnitude and eventually feeds the MSK demod.
 *
 * @param phasors An array of input I/Q samples from the SDR
 * @param len The number of complex samples in the array.
 * @param input_rate The sample rate in samples per second.
 * @note this implementation is an order of magnitude more CPU-intensive than
 * the regular `channels_mix_phasors()` implementation and should only be used
 * for inputs that do not support sample rates which are multiples of INTRATE.
 */
static void channels_mix_phasors_arbitrary(const float complex *restrict phasors, unsigned int len, unsigned int input_rate)
{
	static float complex *restrict D = NULL;
	static unsigned int mix_count = 0, phase_acc = 0;
	const unsigned int nbch = R.nbch;
	const unsigned int N = FIRst.fine_len;
	unsigned int i, n;

	if (unlikely(!len))
		return;

	if (unlikely(!D)) {
		// Allocate one accumlator per channel
		D = calloc(nbch, sizeof(*D));
		if (!D)
			err(EX_OSERR, NULL);
	}

	for (i = 0; i < len; i++) {
		// Process one i/q sample at the device sample rate.
		float complex sample = phasors[i];

		for (n = 0; n < nbch; n++) {
			channel_t *ch = &R.channels[n];
			float phase_mag;

			// Shift this channel from its RF offset down to baseband and store
			// the rotated sample into the shared-coefficient filter history.
			ch->filter_history[ch->filter_hist_idx] = sample * ch->mix_phase;
			if (++ch->filter_hist_idx >= N)
				ch->filter_hist_idx = 0;

			// Advance the oscillator so the next sample uses the correct
			// phase for this channels frequency offset.
			ch->mix_phase *= ch->mix_step;

			// Every MIX_RENORM_INTERVAL, renormalize the phase magnitude, preventing
			// drift towards zero/infinity. Floating point roundoff can slowly change
			// the magnitude of mix_phase. This keeps the oscillator stable.
			if ((mix_count & (MIX_RENORM_INTERVAL - 1U)) == 0) {
				phase_mag = cabsf(ch->mix_phase);
				ch->mix_phase /= phase_mag;
				ch->mix_phase *= ch->mix_scale;
			}
		}
		mix_count++;

		// Convert the arbitrary rate into a steady 12kHz output,
		// and when enough has accumulated, emit a decoder-rate
		// sample to the demodulator.
		phase_acc += INTRATE;
		if (phase_acc >= input_rate) {
			phase_acc -= input_rate;
			for (n = 0; n < nbch; n++) {
				channel_t *ch = &R.channels[n];
				D[n] = fine_filter_output(ch->filter_history, ch->filter_hist_idx);
			}
			channels_push_and_demod_sample(D);
		}
	}
}

/**
 * Digital-Down-Conversion for high sample rates.
 * Apply a shared coarse Kaiser LPF to the input phasor stream (with the digital
 * down-conversion rotation applied per input sample) and decimate by
 * FIRst.coarse_Df.
 * Decimation is a plain periodic FIR over a ring buffer, so the per-input-sample
 * cost is one complex store plus a counter; the filter math runs once per
 * reduced sample (N_c MACs per output instead of N_c per input), which is what
 * keeps the coarse stage cheap at high input rates.
 * @param phasors input phasor stream
 * @param len number of complex samples in phasors
 */
static void ddc_process(const float complex *restrict phasors, const unsigned int len)
{
	static float complex *restrict rbuf = NULL;
	static unsigned int rb_idx = 0;
	const unsigned int N = FIRst.coarse_len;
	float complex rotated;
	unsigned int i, j;

	if (unlikely(!len))
		return;

	if (unlikely(!rbuf)) {
		rbuf = malloc(ACARSDEC_REDUCED_BUF_LEN * sizeof(*rbuf));
		if (!rbuf)
			err(EX_OSERR, NULL);
	}

	for (i = 0; i < len; i++) {
		if (rb_idx == ACARSDEC_REDUCED_BUF_LEN) {
			// buffer full, pass to mixer
			if (FIRst.coarse_mult)
				channels_mix_phasors_direct(rbuf, rb_idx, FIRst.coarse_mult);
			else
				channels_mix_phasors_arbitrary(rbuf, rb_idx, FIRst.coarse_rr);
			rb_idx = 0;
		}

		/* DDC rotation: translate the baseband from Fc towards span_center.
		 The accumulator is advanced after the sample is rotated so the first
		 sample is rotated by exactly 1 (no rotation). */
		rotated = phasors[i] * FIRst.ddc_rot;

		// renormalization
		FIRst.ddc_rot *= FIRst.ddc_step;
		if ((++FIRst.ddc_count & (MIX_RENORM_INTERVAL - 1U)) == 0)
			FIRst.ddc_rot /= cabsf(FIRst.ddc_rot);

		// filter history ring buffer
		COARSE_HIST[FIRst.coarse_hidx++] = rotated;
		if (FIRst.coarse_hidx >= N)
			FIRst.coarse_hidx = 0;

		if (++FIRst.coarse_dcount == FIRst.coarse_Df) {
			float complex acc = 0.0F;
			unsigned int pos;

			FIRst.coarse_dcount = 0;
			/* Most recent sample is at pos. Tap j (j=0 most recent) reads
			 HIST[(pos - j) mod N], which splits at the ring wrap point into
			 two contiguous descending runs - no per-iteration branch. */
			pos = (FIRst.coarse_hidx == 0) ? (N - 1U) : (FIRst.coarse_hidx - 1U);

			for (j = 0; j <= pos; j++)	// vectorizable
				acc += COARSE_HD[j] * COARSE_HIST[pos - j];
			for (; j < N; j++)		// vectorizable
				acc += COARSE_HD[j] * COARSE_HIST[N + pos - j];

			rbuf[rb_idx++] = acc;
		}
	}
}

/**
 * Mix an array of oversampled phasors with each channel local oscillator to retrieve the signal at that channel frequency.
 * Invoke channels_push_and_demod_sample() when enough data has been accumulated.
 *
 * @param phasors an array of oversampled phasors
 * @param len the length of the phasors array (need not be a multiple of oversampling multiplier)
 * @param multiplier the oversampling multiplier
 * @note can process an arbitrary number of phasors, perf benefits are obtained if #len is always an exact multiple of #multiplier,
 * or if #len is larger than #multiplier *2
 *
 * @note when the coarse decimation stage is active (high input rate, see
 * channels_init_sdr_coarse), the input is first decimated to the reduced rate
 * and this function transparently runs the reduced-rate pipeline instead. The
 * multiplier argument is ignored in that case.
 */
void channels_mix_phasors(const float complex *restrict phasors, unsigned int len, const unsigned int multiplier)
{
	if (unlikely(FIRst.coarse_Df > 1U))
		return ddc_process(phasors, len);
	channels_mix_phasors_direct(phasors, len, multiplier);
}

/**
 * Mix an arbitrary-rate (non-multiple of INTRATE) stream with each channel
 * local oscillator to retrieve the signal at that channel frequency.
 * Invoke channels_push_and_demod_sample() when enough data has been accumulated.
 *
 * @param phasors An array of input I/Q samples from the SDR
 * @param len The number of complex samples in the array.
 * @param input_rate The sample rate in samples per second.
 *
 * @note when the coarse decimation stage is active (high input rate, see
 * channels_init_sdr_coarse), the input is first decimated to the reduced rate
 * and this function transparently runs the reduced-rate pipeline instead. The
 * input_rate argument is ignored in that case.
 * @note falls back to channels_mix_phasors_direct() (the integer-rate engine)
 * when input_rate is an exact multiple of INTRATE and the coarse stage is
 * not active.
 */
void channels_mix_phasors_resample(const float complex *restrict phasors, unsigned int len, unsigned int input_rate)
{
	if (unlikely(FIRst.coarse_Df > 1U))
		return ddc_process(phasors, len);
	if (!(input_rate % INTRATE))
		return channels_mix_phasors_direct(phasors, len, input_rate / INTRATE);
	channels_mix_phasors_arbitrary(phasors, len, input_rate);
}
