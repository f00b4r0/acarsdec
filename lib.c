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
#include <stdalign.h>

#if defined(__aarch64__) || defined(__arm__)
 #include <arm_neon.h>
 #if defined(__linux__)
  #include <asm/hwcap.h>
  #include <sys/auxv.h>
 #endif
#endif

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
 * ACARSDEC_FINE_FC_HZ (4.2 kHz) — passband edge. The ACARS MSK signal occupies
 * ~1.2-2.4 kHz above baseband (mark tone at MSKFREQMARK 2400 Hz, space tone at
 * MSKFREQSPACE 1200 Hz, center at 1800 Hz); 4200 puts the -0.1 dB flat passband
 * edge at ~3400 Hz (completely flat across both 1200 Hz space and 2400 Hz mark + sidebands)
 * and hits -65 dB stopband attenuation right at 6250 Hz.

 */
#define ACARSDEC_FINE_FC_HZ 4200.0

/**
 * ACARSDEC_FINE_BETA (6.5) — Kaiser beta. Per the classic Kaiser rule of
 * thumb (beta = 0.1102 * (A - 8.7) for A > 50 dB), 6.5 corresponds to ~67 dB
 * window attenuation.
```
 static double kaiser_beta(const double attenuation_db)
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
#define ACARSDEC_FINE_BETA 6.5

/**
 * ACARSDEC_FINE_MAX_LEN (512) — tap-count cap for the direct (full-rate) path.
 * The filter is sized at 4 taps per INTRATE interval (N = 4 * Fs / INTRATE), so
 * the cap bounds the direct path to Fs <= ~1.5 MSps (512 / 4 * 12000); higher
 * rates route to the coarse decimation stage instead, where the fine filter
 * runs at the reduced rate.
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
 * is sized at 4 taps per INTRATE output interval, i.e. 4 * fs / INTRATE taps.
 * At high sample rates that length explodes (e.g. ~3330 taps at 10 MSps),
 * which is far beyond the ACARSDEC_FINE_MAX_LEN cap. For such rates the
 * phasor stream is first translated to the center of the channels of interest
 * (digital down-conversion), then passed through a shared coarse Kaiser LPF and
 * decimated to a reduced rate that only depends on the span of the channels of
 * interest (not on the center frequency), after which the normal fine filter
 * runs with a modest tap count. The coarse filter is computed once per input
 * rate at init and is shared across all channels.
 */
#define ACARSDEC_COARSE_BETA 5.653		///< coarse filter Kaiser beta (~60dB)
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
	const unsigned int half = n / 2U;
	double sum = 0.0;
	unsigned int i;

	for (i = 0; i < half; i++) {
		const double t = i - center;
		double u;	// Kaiser window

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

		/* Handle center tap if n is odd */
		if (n & 1U) {
			const double val = 2.0 * fc / fs; /* I_0(beta) / I_0(beta) = 1.0 before normalization */
			h[half] = (float)val;
			sum += val;
		}

		const double val = (sin(2.0 * M_PI * fc * t / fs) / (M_PI * t)) * u;
		h[i] = (float)val;
		sum += 2.0 * val;
	}

	/* Normalize the computed half and mirror to the second half */
	if (sum > 0.0) {
		const unsigned int limit = half + (n & 1U);
		for (i = 0; i < limit; i++)
			h[i] = (float)((double)h[i] / sum);
	}

	for (i = 0; i < half; i++)
		h[n - 1U - i] = h[i];
}

/**
 * Number of taps for the fine filter at the given sample rate.
 *
 * Default is:
 * - 4 taps per INTRATE for the integer path
 * - 4 taps per INTRATE output interval for the arbitrary path, rounded up to the nearest multiple of 8 for improved SIMD performance
 * which keeps the filter just long enough to provide good adjacent-channel
 * rejection for the ACARS passband, at modest tap count.
 *
 * @param fs sample rate (Hz)
 * @return even number of taps for 0.5-sample group delay and guaranteed zero at nyquist
 */
static unsigned int fine_filter_length(const double fs)
{
	const unsigned int len = (unsigned int)(4.0 * fs / (double)INTRATE);
	return (len + 1U) & ~1U;	/* Always even */
}

/**
 * Shared fine-filter coefficients. Computed once at init.
 * ACARSDEC_FINE_MAX_LEN caps the filter length; callers must not request
 * more taps than this.
 */
alignas(64) static float FINE_HD[ACARSDEC_FINE_MAX_LEN];

/**
 * Shared coarse-filter coefficients. Computed once at init.
 * ACARSDEC_COARSE_MAX_LEN caps the filter length; callers must not request
 * more taps than this.
 */
alignas(64) static float COARSE_HD[ACARSDEC_COARSE_MAX_LEN];

/** Shared coarse-filter history ring buffer. zeroed at reset, filter ramps up from no history */
alignas(64) static float complex COARSE_HIST[2 * ACARSDEC_COARSE_MAX_LEN];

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
} FIRst __attribute__((aligned(64)));

/**
 * Build the shared fine filter for a given filter length.
 * All channels share the same coefficients.
 *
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
 * Compute one fine filter output sample from a mirrored history ring buffer.
 * NCO version.
 *
 * Operation: let oldest = hist_idx (since hist_idx was already incremented post-write oldest is the index of tap 0,
 * and newest = (oldest == 0) ? (N - 1) : (oldest - 1) is the index of tap N - 1):
 * - As si runs from 0 to half_N - 1:
 *	 - The forward index oldest + si wraps at N after step_fwd = N - oldest iterations
 *	 - The backward index newest - si wraps below 0 after step_rev = newest + 1 iterations
 *	 - Because N is even and oldest + newest == N - 1 (when oldest > 0), step_fwd == N - oldest and step_rev == oldest,
 *	   so one wraps at k_wrap = min(oldest, N - oldest) and the other never wraps before half_N
 * That means at most TWO contiguous loops with zero modulo, zero double-writes, and 50% cache footprint

 * @param hist history buffer (capacity == FIRst.fine_len)
 * @param hist_idx next write index in [0, FIRst.fine_len - 1]
 * @return the complex filtered output sample
 */
static float complex fine_filter_output(const float complex *restrict const hist, const unsigned int hist_idx)
{
	const unsigned int N = FIRst.fine_len;
	const unsigned int half_N = N / 2U;
	float complex acc = 0.0F;
	unsigned int si = 0;

	/* oldest is at hist_idx; newest is at (hist_idx == 0 ? N - 1 : hist_idx - 1) */
	if (hist_idx == 0U) {
		/* No wrap anywhere: oldest = 0..half_N-1, newest = N-1..half_N */
		for (si = 0; si < half_N; si++)
			acc += FINE_HD[si] * (hist[si] + hist[N - 1U - si]);
	} else if (hist_idx <= half_N) {
		/* Reverse pointer (hist_idx - 1 - si) hits 0 first at si == hist_idx */
		const unsigned int first = hist_idx;
		const unsigned int rev_base = hist_idx - 1U;

		for (si = 0; si < first; si++)
			acc += FINE_HD[si] * (hist[hist_idx + si] + hist[rev_base - si]);
		for (; si < half_N; si++)
			acc += FINE_HD[si] * (hist[hist_idx + si] + hist[N + rev_base - si]);
	} else {
		/* Forward pointer (hist_idx + si) hits N first at si == N - hist_idx */
		const unsigned int first = N - hist_idx;
		const unsigned int rev_base = hist_idx - 1U;

		for (si = 0; si < first; si++)
			acc += FINE_HD[si] * (hist[hist_idx + si] + hist[rev_base - si]);
		for (; si < half_N; si++)
			acc += FINE_HD[si] * (hist[hist_idx + si - N] + hist[rev_base - si]);
	}

	return acc;
}

/**
 * Compute one fine filter output sample from a non-mirrored history ring buffer.
 * Local oscillator table version spanning 4 INTRATE intervals (N == 4 * multiplier).
 *
 * The integer path rotates samples with a per-interval local oscillator table for speed.
 * Because the history spans exactly 4 intervals (N = 4 * multiplier), the samples of the older segment carry
 * 1, 2 and 3 extra interval of rotation (exp(-j*2*pi*delta_f*multiplier/Fs)) relative to the newest segment.
 * The per-channel correction factor e^{+j*theta}, theta = 2*pi*delta_f/INTRATE, applied to the older segments
 * per Horner's rule (which evaluates S0 + corr*(S1 + corr*(S2 + corr*S3)) with just 3 complex multiplications)
 * restores phase continuity and the true filter response. Without it the narrowband target signal cancels across
 * interval boundaries in the FIR sum.
 *
 * @param hist history buffer (capacity FIRst.fine_len)
 * @param hist_idx next write index in [0, FIRst.fine_len - 1]
 * @param corr complex correction factor for the older segment
 * @return the complex filtered output sample
 */
static float complex fine_filter_output_int(const float complex *restrict const hist,
					    const unsigned int hist_idx,
					    const float complex corr)
{
	const unsigned int N = FIRst.fine_len;
	const unsigned int m = N / 4U;	/* == multiplier */

	/* hist_idx is ALWAYS 0, m, 2*m, or 3*m */
	const unsigned int i0 = hist_idx;
	const unsigned int i1 = (i0 + m >= N) ? (i0 + m - N) : (i0 + m);
	const unsigned int i2 = (i1 + m >= N) ? (i1 + m - N) : (i1 + m);
	const unsigned int i3 = (i2 + m >= N) ? (i2 + m - N) : (i2 + m);

	const float complex *restrict p3 = &hist[i0];	/* Oldest interval (3 intervals behind) */
	const float complex *restrict p2 = &hist[i1];	/* 2 intervals behind */
	const float complex *restrict p1 = &hist[i2];	/* 1 interval behind */
	const float complex *restrict p0 = &hist[i3];	/* Most recent interval */

	float complex S0 = 0.0F, S1 = 0.0F, S2 = 0.0F, S3 = 0.0F;
	unsigned int si;

	/* Pass 1: older two intervals (keeps live YMM registers <= 6, zero spills) */
	for (si = 0; si < m; si++) {
		S3 += FINE_HD[si]     * p3[si];
		S2 += FINE_HD[m + si] * p2[si];
	}

	/* Pass 2: newer two intervals */
	for (si = 0; si < m; si++) {
		S1 += FINE_HD[2U * m + si] * p1[si];
		S0 += FINE_HD[3U * m + si] * p0[si];
	}

	return S0 + corr * (S1 + corr * (S2 + corr * S3));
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
 * Sparse search for the minimum even number of taps for a Kaiser-windowed low-pass FIR.
 * Start from the algebraic estimation, do an exponentional downward search for the low boundary,
 * then a binary search between these upper and lower bounds.
 * It might miss some shorter optimums but that's ok.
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
	unsigned int high, low = 1U, step = 2U;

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
	high = (high + 1U) & ~1U;	// even up
	// clamp
	if (high > ACARSDEC_COARSE_MAX_LEN)
		high = ACARSDEC_COARSE_MAX_LEN;

	/* 2. Downward exponential search to find a tight lower bound near the ceiling - tests even taps */
	while (high > 2U) {
		unsigned int test_n = (high > step) ? (high - step) : 2U;

		kaiser_filter_design(hbuf, test_n, fc, fs, ACARSDEC_COARSE_BETA);
		max_att = coarse_filter_max_stopband(hbuf, test_n, fs, fstop);
		vprerr("coarse filter candidate: %u taps, stopband peak %.2f dB\n",
		       test_n, 20.0 * log10(max_att > 0.0 ? max_att : 1e-30));

		if (max_att <= target_att) {	// Still meets spec; tighten upper bound
			high = test_n;
			step *= 2U;
		}
		else { 				// Spec failed; we now have a tight [low, high] window
			low = test_n + 2U;
			break;
		}
	}

	/* 3. Binary search within the localized [low, high] window - even taps */
	while (low < high) {
		unsigned int mid = (low + (high - low) / 2U) & ~1U;

		kaiser_filter_design(hbuf, mid, fc, fs, ACARSDEC_COARSE_BETA);
		max_att = coarse_filter_max_stopband(hbuf, mid, fs, fstop);
		vprerr("coarse filter candidate: %u taps, stopband peak %.2f dB\n",
		       mid, 20.0 * log10(max_att > 0.0 ? max_att : 1e-30));

		if (max_att <= target_att)	// Still meets spec; try fewer taps
			high = mid;
		else				// Spec failed; need more taps
			low = mid + 2U;
	}

	// if we're still clamped, we most likely haven't found a working filter
	return ((high < ACARSDEC_COARSE_MAX_LEN) ? high : 0);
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
 * Allocate and init the internal state for a high-samplerate input down conversion.
 *
 * The phasor stream is decimated by FIRst.coarse_Df (integer factor) with a shared coarse Kaiser LPF ,
 * then the reduced-rate pipeline runs at fs/Df. This keeps  per-sample mixing work proportional to
 * the reduced rate, instead of the full input rate.
 *
 * The reduced rate is chosen to be an exact multiple of INTRATE when feasible (scan rmult >= ceil(fs_req/INTRATE)
 * upward for the first value whose decimation factor is an exact integer >= 2): to favor the cheaper exact integer-rate path,
 * Falls back to the minimal passband-feasible reduced rate otherwise.
 *
 * @param Fc the chosen center frequency - modified if this function succeeds
 * @param input_rate the chosen sampling rate - modified if this function succeeds
 * @param scale the phasor scale (e.g. 1.0F for complex float32 phasors)
 * @return 0 on success, 1 on failure
 */
static int channels_init_sdr_ddc(unsigned int *Fc, unsigned int *input_rate, const float scale)
{
	const double fs = *input_rate;
	double span, span_center, fedge, fs_req, reduced = 0.0;
	unsigned int Df = 0, rmult = 0;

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
		// fall back to the minimal reduced rate that satisfies the passband constraint
		Df = (unsigned int)(fs / fs_req);
		if (Df >= 1)
			reduced = fs / (double)Df;
	}

	if (Df < 2) {
		// no decimation possible: give up
		fprintf(stderr, "ERROR: coarse init: span too large for decimation (fs=%uHz span=%.0fHz)\n",
				(unsigned int)fs, span);
		return 1;
	}

	/* DDC phase accumulator: rotate by e^{+j 2*pi*(Fc - span_center)*t/fs} per
	 input sample (the baseband moves from Fc towards span_center). */
	const double input_center = *Fc;
	FIRst.ddc_step = cexpf((float)(2.0 * M_PI * (input_center - span_center) / fs) * I);
	FIRst.ddc_rot = 1.0F;
	FIRst.ddc_count = 0;

	/* adaptive-length shared coarse filter at the full input rate, cut off below the reduced-rate
	 Nyquist so it passes the ACARS span and rejects everything that would alias after the decimation. */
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
	FIRst.coarse_hidx = 0;
	FIRst.coarse_dcount = 0;
	memset(COARSE_HIST, 0, sizeof(COARSE_HIST));

	vprerr("DDC enabled: %.3f MS/s => %.3f MS/s | %.1f kHz -> %.1f kHz (%u taps, decimation=%u, edge fc=%.0f Hz, span=%.0f kHz, mult=%d)\n",
	       fs / 1e6, reduced / 1e6, input_center / 1e3, span_center / 1e3, coarse_len, Df, fedge, span / 1e3, rmult);

	*Fc = (unsigned int)span_center;
	*input_rate = (unsigned int)reduced;

	return 0;
}

/**
 * Allocate and init the internal oscillator and filter history buffers.
 * Will automatically enable decimation and select the oscillator tables vs NCO variants as needed.
 * @param Fc the chosen center frequency
 * @param input_rate  the chosen sampling rate (may or may not be an INTRATE multiple)
 * @param scale the phasor scale (e.g. 1.0F for complex float32 phasors; 32768.0F for int16 phasors, ...)
 * @return 0 on success, 1 on failure
 */
static int channels_init_sdr_generic(unsigned int Fc, unsigned int input_rate, float scale)
{
	unsigned int n, mult, filter_len;

	if (!input_rate)
		return 1;

	coarse_filter_disable();

	filter_len = fine_filter_length((double)input_rate);

	// High input rate: try DDC
	if (filter_len > ACARSDEC_FINE_MAX_LEN){
		if (channels_init_sdr_ddc(&Fc, &input_rate, scale))
			return 1;
		else
			filter_len = fine_filter_length((double)input_rate);
	}

	fine_filter_init(filter_len, (double)input_rate);
	if (FIRst.fine_len == 0) {
		fprintf(stderr, "ERROR: fine filter length out of range (input_rate=%u)\n", input_rate);
		return 1;
	}

	mult = (!(input_rate % INTRATE)) ? input_rate / INTRATE : 0;
	vprerr("init %s mode\n", mult ? "direct" : "resampling");

	for (n = 0; n < R.nbch; n++) {
		channel_t *ch = &R.channels[n];
		unsigned int firhlen = FIRst.fine_len;
		const double delta_f = (double)ch->Fr - (double)Fc;
		const float correctionPhase = (float)(2.0 * M_PI * delta_f / input_rate);

		ch->dm_buffer = malloc(DMBUFSZ * sizeof(*ch->dm_buffer));
		ch->filter_history = aligned_alloc(64, align64_size(firhlen * sizeof(*ch->filter_history)));
		memset(ch->filter_history, 0, align64_size(firhlen * sizeof(*ch->filter_history)));
		if (ch->dm_buffer == NULL || ch->filter_history == NULL) {
			perror(NULL);
			return 1;
		}

		ch->filter_hist_idx = 0;

		vprerr("#%d: Fc = %uHz, Fr = %uHz, phase = % f (%+dHz)\n",
		       n+1, Fc, ch->Fr, correctionPhase, (signed)(ch->Fr - Fc));

		if (mult) {
			// enable integer multiple SR path
			unsigned int ind;

			ch->oscillator = aligned_alloc(64, align64_size(mult * sizeof(*ch->oscillator)));
			if (ch->oscillator == NULL) {
				perror(NULL);
				return 1;
			}

			for (ind = 0; ind < mult; ind++)
				ch->oscillator[ind] = cexpf(correctionPhase * ind * -I) / scale;

			/* per-interval phase factor applied at emission time to the older history
			   segment (see fine_filter_output_int). theta = 2*pi*delta_f/INTRATE. */
			ch->interval_corr = cexpf(fmodf(correctionPhase * mult, 2.0F * M_PI) * I);
		}
		else {
			// fallback to arbitrary SR path
			ch->oscillator = NULL;
			ch->mix_scale = ch->mix_phase = 1.0F / scale;
			ch->mix_step = cexpf(correctionPhase * -I);
		}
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
 * @param D an R.nbch-wide array of oversampled I/Q pairs
 */
static void channels_push_and_demod_sample(const float complex *restrict D)
{
	static unsigned int counter = 0;
	const unsigned int nbch = R.nbch;
	unsigned int n;

	// each dm_buffer sample is made of a the magnitude of a rateMult-oversampled I/Q pair.
	// dm-buffer is rateMult-downsampled
	for (n = 0; n < nbch; n++)
		R.channels[n].dm_buffer[counter] = cabsf(D[n]);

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
 * Integer-rate (rate = multiplier * INTRATE) mixing internal engine.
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
static void mix_phasors_direct(const float complex *restrict phasors, unsigned int len, const unsigned int multiplier)
{
	static unsigned int ind = 0;
	static float complex *restrict D = NULL;
	const unsigned int nbch = R.nbch;
	const unsigned int N = FIRst.fine_len;
	unsigned int n, k = 0;

	if (unlikely(!len))
		return;

	if (unlikely(!D)) {
		D = malloc(nbch * sizeof(*D));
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

	// then use vectorizable loops for the remainder of the buffer
	while (len) {
		const unsigned int lim = unlikely(len < multiplier) ? len : multiplier;
		unsigned int k2;

		for (n = 0; n < nbch; n++) {
			channel_t *ch = &R.channels[n];
			float complex *restrict hist = ASSUME_ALIGNED64(ch->filter_history);
			const float complex *restrict osc = ASSUME_ALIGNED64(ch->oscillator);
			unsigned int pos = ch->filter_hist_idx;

			/* pos is 0 or multiplier, and lim <= multiplier, so pos + lim <= N always holds */
			for (k2 = 0; k2 < lim; k2++)
				hist[pos + k2] = phasors[k2] * osc[k2];

			pos += lim;
			if (pos >= N)
				pos = 0;
			ch->filter_hist_idx = pos;
		}

		/*
		 NB because N = 2 * multiplier and mix_phasors_direct always aligns to multiplier
		 boundaries (ind starts at 0, advances by multiplier), ch->filter_hist_idx can only ever be 0 or
		 multiplier (N / 2) when fine_filter_output_int() is called.
		 • If hist_idx == 0: win is &hist[0], so S_old uses hist[0 .. half - 1] and S_cur uses hist[half .. N - 1].
		 • If hist_idx == half: win is &hist[half], so S_old uses hist[half .. N - 1] and S_cur uses hist[0 .. half - 1].
		 */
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
 * Arbitrary rate mixing internal engine.
 *
 * This function handles sample rates that are not clean integer multiples
 * of INTRATE. It breaks out the mixer phase and INTRATE output timing
 * explicitly. Once enough data has been processed, the demodulator is called.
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
 */
static void mix_phasors_arbitrary(const float complex *restrict phasors, unsigned int len, unsigned int input_rate)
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
		D = malloc(nbch * sizeof(*D));
		if (!D)
			err(EX_OSERR, NULL);
	}

	for (i = 0; i < len; i++) {
		// Process one i/q sample at the device sample rate.
		const float complex sample = phasors[i];

		for (n = 0; n < nbch; n++) {
			channel_t *ch = &R.channels[n];
			float phase_mag;
			const float complex rotated = sample * ch->mix_phase;
			float complex *restrict hist = ASSUME_ALIGNED64(ch->filter_history);
			const unsigned int idx = ch->filter_hist_idx;

			// Shift this channel from its RF offset down to baseband and store
			// the rotated sample into the shared-coefficient filter history.
			hist[idx]     = rotated;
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

		/*
		 - When hist_idx has just wrapped to 0, the newest sample was written at N - 1 (and 2N - 1),
		   so the contiguous window of N samples starts at hist_idx (0) and ends at N - 1.
		 - When hist_idx is k (1 <= k < N), the newest sample was written at k - 1 (and k - 1 + N),
		   so the contiguous window of N samples starts at hist_idx (k) and ends at k + N - 1.
		 In every case, because hist_idx was already incremented post-write, &hist[hist_idx] points
		 directly to the oldest sample of the contiguous N-sample window.
		 */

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
 * Scalar Symmetric DDC FIR dot (may be auto-vectorized).
 * @param HD filter coefficients
 * @param hist_win mirrored history ring buffer (2 * N elements)
 * @param N number of filter elements
 * @return the FIR result
 */
static float complex fir_sym_scalar(const float *restrict HD, const float complex *restrict hist_win,
				    const unsigned int N)
{
	const float *restrict hd = ASSUME_ALIGNED64(HD);
	const unsigned int half_N = N / 2U;
	float complex acc = 0.0F;

	for (unsigned int j = 0; j < half_N; j++)	// vectorizable
		acc += hd[j] * (hist_win[j] + hist_win[N - 1U - j]);

	return acc;
}

#if defined(__aarch64__) || defined(__arm__)
 #if defined(__arm__) && !defined(__aarch64__)
// Allows compiling this specific function with NEON even when the rest of the
// binary targets baseline armhf (ARMv6/ARMv7 without NEON).
__attribute__((target("fpu=neon-vfpv4")))
 #endif
/**
 * Portable NEON Symmetric FIR dot (works on both arm64 and 32-bit armhf).
 * @param HD filter coefficients
 * @param hist_win mirrored history ring buffer (2 * N elements)
 * @param N number of filter elements
 * @return the FIR result
 */
static float complex fir_sym_neon(const float *restrict HD, const float complex *restrict hist_win,
				  const unsigned int N)
{
	const float *restrict hd = ASSUME_ALIGNED64(HD);
	const float *restrict h = (const float *restrict)hist_win;
	const unsigned int half_N = N / 2U;
	unsigned int j = 0;

	// Two independent accumulators break the FMA latency chain on ARM64
	float32x4_t acc0 = vdupq_n_f32(0.0f);
	float32x4_t acc1 = vdupq_n_f32(0.0f);

	// Process 4 complex taps (8 floats) per iteration
	for (; j + 4 <= half_N; j += 4) {
		// Load 4 filter coefficients: [c0, c1, c2, c3]
		float32x4_t c = vld1q_f32(&hd[j]);

		// Duplicate coefficients to match interleaved [re, im]:
		// c_lo = [c0, c0, c1, c1], c_hi = [c2, c2, c3, c3]
		float32x4x2_t c_dup = vzipq_f32(c, c);

		// Forward samples: [re0, im0, re1, im1] and [re2, im2, re3, im3]
		float32x4_t fwd_lo = vld1q_f32(&h[2 * j]);
		float32x4_t fwd_hi = vld1q_f32(&h[2 * j + 4]);

		// Reverse samples from end of window
		// Load [re_{N-4}, im_{N-4}, re_{N-3}, im_{N-3}] and swap pairs -> [re_{N-3}, im_{N-3}, re_{N-4}, im_{N-4}]
		unsigned int rev = 2 * (N - j - 4);
		float32x4_t tmp_hi = vld1q_f32(&h[rev]);
		float32x4_t tmp_lo = vld1q_f32(&h[rev + 4]);
		float32x4_t rev_hi = vextq_f32(tmp_hi, tmp_hi, 2);
		float32x4_t rev_lo = vextq_f32(tmp_lo, tmp_lo, 2);

		// Symmetric sum + Multiply-Accumulate
		acc0 = vfmaq_f32(acc0, vaddq_f32(fwd_lo, rev_lo), c_dup.val[0]);
		acc1 = vfmaq_f32(acc1, vaddq_f32(fwd_hi, rev_hi), c_dup.val[1]);
	}

	// Horizontal sum of vector accumulators into single [re, im] pair
	acc0 = vaddq_f32(acc0, acc1);
	float32x2_t sum = vadd_f32(vget_low_f32(acc0), vget_high_f32(acc0));

	float re = vget_lane_f32(sum, 0);
	float im = vget_lane_f32(sum, 1);

	// Scalar cleanup for remaining taps (if half_N is not a multiple of 4)
	for (; j < half_N; j++) {
		float complex s = hist_win[j] + hist_win[N - 1U - j];
		re += hd[j] * crealf(s);
		im += hd[j] * cimagf(s);
	}

	return re + im * I;
}

/**
 * Runtime CPU feature detection.
 * Check if VFPv4 NEON features are available.
 * @return true VFPv4 is available, false otherwise
 */
static inline bool cpu_has_neon_vfpv4(void)
{
 #if defined(__aarch64__)
	return true;
 #elif defined(__arm__)
  #if defined(__ARM_NEON) && defined(__ARM_FEATURE_FMA)
	return true;
  #elif defined(__linux__) && defined(HWCAP_NEON) && defined(HWCAP_VFPv4)
	unsigned long hwcap = getauxval(AT_HWCAP);
	return (hwcap & (HWCAP_NEON | HWCAP_VFPv4)) == (HWCAP_NEON | HWCAP_VFPv4);
  #else
	return false;
  #endif
 #else
	return false;
 #endif
}
#endif	/* defined(__aarch64__) || defined(__arm__) */

typedef float complex (*fir_sym_fn_t)(const float *restrict, const float complex *restrict, const unsigned int);

/**
 * FIR dot runtime implementation selector.
 * @return function pointer to the selected FIR implementation
 */
static fir_sym_fn_t get_fir_sym_impl(void)
{
	static fir_sym_fn_t impl = NULL;
	if (unlikely(!impl)) {
#if defined(__aarch64__) || defined(__arm__)
		bool hasneon = cpu_has_neon_vfpv4();
		if (hasneon)
			vprerr("DDC: enabling NEON FIR\n");
		impl = hasneon ? fir_sym_neon : fir_sym_scalar;
#else
		impl = fir_sym_scalar;
#endif
	}
	return impl;
}

/**
 * Digital-Down-Conversion for high sample rates.
 *
 * Apply a shared coarse Kaiser LPF to the input phasor stream (with the digital
 * down-conversion rotation applied per input sample) and decimate by
 * FIRst.coarse_Df.
 * Decimation uses a mirrored ring buffer (2 * N elements) so the filter math
 * runs as a single contiguous, symmetrically folded loop once per reduced sample
 * (N_c / 2 MACs per output), keeping the coarse stage cheap at high input rates.
 *
 * @param phasors input phasor stream
 * @param len number of complex samples in phasors
 */
static void ddc_process(const float complex *restrict phasors, const unsigned int len)
{
	static float complex *restrict rbuf = NULL;
	static unsigned int rb_idx = 0;
	const fir_sym_fn_t fir_sym = get_fir_sym_impl();
	const unsigned int N = FIRst.coarse_len;
	float complex rotated;
	unsigned int i;

	if (unlikely(!len))
		return;

	if (unlikely(!rbuf)) {
		rbuf = malloc(ACARSDEC_REDUCED_BUF_LEN * sizeof(*rbuf));
		if (!rbuf)
			err(EX_OSERR, NULL);
	}

	for (i = 0; i < len; i++) {
		unsigned int idx;

		/* DDC rotation: translate the baseband from Fc towards span_center.
		 The accumulator is advanced after the sample is rotated so the first
		 sample is rotated by exactly 1 (no rotation). */
		rotated = phasors[i] * FIRst.ddc_rot;

		// renormalization
		FIRst.ddc_rot *= FIRst.ddc_step;
		if ((++FIRst.ddc_count & (MIX_RENORM_INTERVAL - 1U)) == 0)
			FIRst.ddc_rot /= cabsf(FIRst.ddc_rot);

		// Mirrored filter history ring buffer (COARSE_HIST has capacity 2 * N)
		idx = FIRst.coarse_hidx;
		COARSE_HIST[idx]     = rotated;
		COARSE_HIST[idx + N] = rotated;

		if (++FIRst.coarse_hidx >= N)
			FIRst.coarse_hidx = 0;

		if (++FIRst.coarse_dcount == FIRst.coarse_Df) {
			FIRst.coarse_dcount = 0;

			if (unlikely(rb_idx == ACARSDEC_REDUCED_BUF_LEN)) {
				// buffer full, pass to mixer
				if (FIRst.coarse_mult)
					mix_phasors_direct(rbuf, rb_idx, FIRst.coarse_mult);
				else
					mix_phasors_arbitrary(rbuf, rb_idx, FIRst.coarse_rr);
				rb_idx = 0;
			}

			/* Single contiguous, symmetrically folded FIR loop (requires N to be even).
			 Because coarse_hidx was already incremented post-write, &COARSE_HIST[coarse_hidx]
			 points directly to the oldest sample in the N-sample window. */
			float complex acc = fir_sym(COARSE_HD, &COARSE_HIST[FIRst.coarse_hidx], N);

			rbuf[rb_idx++] = acc;
		}
	}
}

/**
 * Mix an array of oversampled phasors with each channel local oscillator to retrieve the signal at that channel frequency.
 *
 * @param phasors an array of oversampled phasors
 * @param len the length of the phasors array (need not be a multiple of oversampling multiplier)
 * @param multiplier the oversampling multiplier
 * @note can process an arbitrary number of phasors, perf benefits are obtained if #len is always an exact multiple of #multiplier,
 * or if #len is larger than #multiplier *2
 *
 * @note when the coarse decimation stage is active (high input rate, see
 * channels_init_sdr_ddc), the input is first decimated to the reduced rate
 * and this function transparently runs the reduced-rate pipeline instead. The
 * multiplier argument is ignored in that case.
 */
void channels_mix_phasors(const float complex *restrict phasors, unsigned int len, const unsigned int multiplier)
{
	if (unlikely(FIRst.coarse_Df > 1U))
		return ddc_process(phasors, len);
	mix_phasors_direct(phasors, len, multiplier);
}

/**
 * Mix an arbitrary-rate (non-multiple of INTRATE) stream with each channel
 * local oscillator to retrieve the signal at that channel frequency.
 *
 * @param phasors An array of input I/Q samples from the SDR
 * @param len The number of complex samples in the array.
 * @param input_rate The sample rate in samples per second.
 *
 * @note when the coarse decimation stage is active (high input rate, see
 * channels_init_sdr_ddc), the input is first decimated to the reduced rate
 * and this function transparently runs the reduced-rate pipeline instead. The
 * input_rate argument is ignored in that case.
 * @note falls back to mix_phasors_direct() (the integer-rate engine)
 * when input_rate is an exact multiple of INTRATE and the coarse stage is
 * not active.
 * @note this implementation can be an order of magnitude more CPU-intensive than
 * the regular `channels_mix_phasors()` implementation and should only be used
 * for inputs that do not support sample rates which are multiples of INTRATE.
 */
void channels_mix_phasors_resample(const float complex *restrict phasors, unsigned int len, unsigned int input_rate)
{
	if (unlikely(FIRst.coarse_Df > 1U))
		return ddc_process(phasors, len);
	if (!(input_rate % INTRATE))
		return mix_phasors_direct(phasors, len, input_rate / INTRATE);
	mix_phasors_arbitrary(phasors, len, input_rate);
}
