/*
 *  Copyright (c) 2015 Thierry Leconte
 *  Copyright (c) 2025 Franco Venturi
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
 */

#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <unistd.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include "acarsdec.h"
#include "lib.h"
#include <sdrplay_api.h>

#define ERRPFX	"ERROR: SDRplay: "
#define WARNPFX	"WARNING: SDRplay: "

static unsigned int Fc;
static sdrplay_api_DeviceT device;

int initSdrplay(char *optarg)
{
	int r;
	sdrplay_api_DeviceT devices[4];
	sdrplay_api_ErrT err;

	if (!optarg)
		return 1;	// cannot happen with getopt()

	R.ts = true;
	
	char *serialNumber = NULL;
	int rspSequenceNumber = -1;
	if (strlen(optarg) == 10 && strspn(optarg, "0123456789ABCDEF") == 10) {
		serialNumber = optarg;
	} else if (strlen(optarg) == 1 && strspn(optarg, "0123456789") == 1) {
		rspSequenceNumber = atoi(optarg);
	} else {
		fprintf(stderr, ERRPFX "invalid RSP serial number or sequence number (0..3): %s\n", optarg);
		return 2;
	}

	if (!R.rateMult)
		R.rateMult = min_multiplier(R.minFc, R.maxFc);

	// SDRplay hardware sampling rate starts at 2MSps, lower rates are achieved via decimation
	unsigned int sr = INTRATE * R.rateMult;
	int decimation = 1;
	while (sr < 2000000 && decimation <= 32) {
		sr *= 2;
		decimation *= 2;
	}

	if (!R.gRdB)
		R.gRdB = -100;	// AGC

	Fc = find_centerfreq(R.minFc, R.maxFc, R.rateMult);
	if (Fc == 0)
		return 5;

	r = channels_init_sdr(Fc, R.rateMult, 32768.0F);
	if (r)
		return r;

	/* open SDRplay API and check version */
	err = sdrplay_api_Open();
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "Open failed: %s\n", sdrplay_api_GetErrorString(err));
		return -1;
	}
	float ver;
	err = sdrplay_api_ApiVersion(&ver);
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "ApiVersion failed: %s\n", sdrplay_api_GetErrorString(err));
		goto fail;
	}	   
	if (ver != SDRPLAY_API_VERSION) {
		fprintf(stderr, ERRPFX "API version mismatch - expected=%.2f found=%.2f\n", SDRPLAY_API_VERSION, ver);
		goto fail;
	}

	/* select device */
	err = sdrplay_api_LockDeviceApi();
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "LockDeviceApi failed: %s\n", sdrplay_api_GetErrorString(err));
		goto fail;
	}
	unsigned int ndevices = sizeof(devices) / sizeof(devices[0]);
	err = sdrplay_api_GetDevices(devices, &ndevices, ndevices);
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "GetDevices failed: %s\n", sdrplay_api_GetErrorString(err));
		goto unlockfail;
	}
	int deviceIndex = -1;
	if (serialNumber != NULL) {
		for (unsigned int i = 0; i < ndevices; i++) {
			if (devices[i].valid &&
			   (strcmp(devices[i].SerNo, serialNumber) == 0)) {
				deviceIndex = i;
				break;
			}
		}
	} else if (rspSequenceNumber >= 0) {
		if (ndevices > rspSequenceNumber)
			deviceIndex = rspSequenceNumber;
	}
	if (deviceIndex == -1) {
		fprintf(stderr, ERRPFX "RSP not found or not available\n");
		goto unlockfail;
	}
	device = devices[deviceIndex];

	/* for RSPduo make sure single tuner mode is available */
	if (device.hwVer == SDRPLAY_RSPduo_ID) {
		if ((device.rspDuoMode & sdrplay_api_RspDuoMode_Single_Tuner) != sdrplay_api_RspDuoMode_Single_Tuner) {
			fprintf(stderr, ERRPFX "RSPduo single tuner mode not available\n");
			goto unlockfail;
		}
		device.rspDuoMode = sdrplay_api_RspDuoMode_Single_Tuner;
		device.tuner = sdrplay_api_Tuner_A;
	}

	err = sdrplay_api_SelectDevice(&device);
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "SelectDevice failed: %s\n", sdrplay_api_GetErrorString(err));
		goto unlockfail;
	}

	err = sdrplay_api_UnlockDeviceApi();
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "UnlockDeviceApi failed: %s\n", sdrplay_api_GetErrorString(err));
		goto unlockfail;
	}

	/* select device settings */
	sdrplay_api_DeviceParamsT *device_params;
	err = sdrplay_api_GetDeviceParams(device.dev, &device_params);
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "GetDeviceParams failed: %s\n", sdrplay_api_GetErrorString(err));
		goto fail;
	}

	device_params->devParams->mode = sdrplay_api_BULK;

	sdrplay_api_RxChannelParamsT *rx_channel_params = device_params->rxChannelA ;
	device_params->devParams->fsFreq.fsHz = (double)sr;
	rx_channel_params->ctrlParams.decimation.enable = decimation > 1;
	rx_channel_params->ctrlParams.decimation.decimationFactor = decimation;
	rx_channel_params->tunerParams.ifType = sdrplay_api_IF_Zero;
	rx_channel_params->tunerParams.rfFreq.rfHz = Fc;

	uint32_t bw = (min_samplerate(R.minFc, R.maxFc) - 2 * INTRATE) / 1000U;
	sdrplay_api_Bw_MHzT bwt = sdrplay_api_BW_Undefined;
	if (bw <= 200U) bwt = sdrplay_api_BW_0_200;
	else if (bw <= 300U) bwt = sdrplay_api_BW_0_300;
	else if (bw <= 600U) bwt = sdrplay_api_BW_0_600;
	else if (bw <= 1536U) bwt = sdrplay_api_BW_1_536;
	else if (bw <= 5000U) bwt = sdrplay_api_BW_5_000;
	else if (bw <= 6000U) bwt = sdrplay_api_BW_6_000;
	else if (bw <= 7000U) bwt = sdrplay_api_BW_7_000;
	else if (bw <= 8000U) bwt = sdrplay_api_BW_8_000;
	rx_channel_params->tunerParams.bwType = bwt;

	vprerr("Setting center freq: %.4f MHz, sample rate: %.4f MS/s, decimation factor: %d, bandwidth: %d kHZ\n",
	       Fc / 1e6, sr / 1e6, decimation, bwt);

	if (R.gRdB == -100) {
		rx_channel_params->ctrlParams.agc.enable = sdrplay_api_AGC_5HZ;
		rx_channel_params->ctrlParams.agc.setPoint_dBfs = -30;	// from dumpvdl2
		vprerr("AGC enabled, setpoint at -30 dBFS\n");
	} else {
		rx_channel_params->ctrlParams.agc.enable = sdrplay_api_AGC_DISABLE;
		rx_channel_params->tunerParams.gain.gRdB = R.gRdB;
		rx_channel_params->tunerParams.gain.LNAstate = R.lnaState;
		vprerr("IF gain reduction: %d, LNA state: %d\n", R.gRdB, R.lnaState);
	}
	device_params->devParams->ppm = (double)(R.ppm);

	if (R.antenna != NULL) {
		int antennaOK = 0;
		switch (device.hwVer) {
			case SDRPLAY_RSP2_ID:
				if (strcmp(R.antenna, "A") == 0) {
					antennaOK = 1;
					rx_channel_params->rsp2TunerParams.antennaSel = sdrplay_api_Rsp2_ANTENNA_A;
				} else if (strcmp(R.antenna, "B") == 0) {
					antennaOK = 1;
					rx_channel_params->rsp2TunerParams.antennaSel = sdrplay_api_Rsp2_ANTENNA_B;
				}
				break;
			case SDRPLAY_RSPdx_ID:
			case SDRPLAY_RSPdxR2_ID:
				if (strcmp(R.antenna, "A") == 0) {
					antennaOK = 1;
					device_params->devParams->rspDxParams.antennaSel = sdrplay_api_RspDx_ANTENNA_A;
				} else if (strcmp(R.antenna, "B") == 0) {
					antennaOK = 1;
					device_params->devParams->rspDxParams.antennaSel = sdrplay_api_RspDx_ANTENNA_B;
				} else if (strcmp(R.antenna, "C") == 0) {
					antennaOK = 1;
					device_params->devParams->rspDxParams.antennaSel = sdrplay_api_RspDx_ANTENNA_C;
				}
				break;
			default:
				fprintf(stderr, ERRPFX "cannot select antenna port: not supported\n");
				goto fail;
		}
		if (!antennaOK) {
			fprintf(stderr, ERRPFX "invalid antenna: %s\n", R.antenna);
			goto fail;
		}
	}

	if (R.bias) {
		switch (device.hwVer) {
			case SDRPLAY_RSP1A_ID:
			case SDRPLAY_RSP1B_ID:
				rx_channel_params->rsp1aTunerParams.biasTEnable = R.bias;
				break;
			case SDRPLAY_RSP2_ID:
				rx_channel_params->rsp2TunerParams.biasTEnable = R.bias;
				break;
			case SDRPLAY_RSPduo_ID:
				rx_channel_params->rspDuoTunerParams.biasTEnable = R.bias;
				break;
			case SDRPLAY_RSPdx_ID:
			case SDRPLAY_RSPdxR2_ID:
				device_params->devParams->rspDxParams.biasTEnable = R.bias;
				break;
			default:
				fprintf(stderr, WARNPFX "not enabling Bias-T: not supported\n");
		}
	}

	return 0;

unlockfail:
	sdrplay_api_UnlockDeviceApi();
fail:
	sdrplay_api_Close();
	return -1;
}

static void sdrplayRXCallback(short *restrict xi,
			      short *restrict xq,
			      sdrplay_api_StreamCbParamsT *params,
			      unsigned int numSamples,
			      unsigned int reset,
			      void *cbContext);
void sdrplayEventCallback(sdrplay_api_EventT eventId,
			  sdrplay_api_TunerSelectT tuner,
			  sdrplay_api_EventParamsT *params,
			  void *cbContext);

int runSdrplaySample(void)
{
	sdrplay_api_ErrT err;

	sdrplay_api_CallbackFnsT callbackFns = {
		sdrplayRXCallback,
		NULL,
		sdrplayEventCallback
	};

	err = sdrplay_api_Init(device.dev, &callbackFns, NULL);
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "Init failed: %s\n", sdrplay_api_GetErrorString(err));
		goto fail;
	}

	while (R.running)
		pause();

	err = sdrplay_api_Uninit(device.dev);
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "Uninit failed: %s\n", sdrplay_api_GetErrorString(err));
		goto fail;
	}

	return 0;

fail:
	sdrplay_api_Close();
	return -1;
}

static unsigned int nextSampleNum = 0xffffffff;

static void sdrplayRXCallback(short *restrict xi,
			      short *restrict xq,
			      sdrplay_api_StreamCbParamsT *params,
			      unsigned int numSamples,
			      unsigned int reset,
			      void *cbContext)
{
	const unsigned int rate_mult = R.rateMult;
	float complex phasors[rate_mult] __attribute__((aligned(16)));
	unsigned int i, j, lim;

	(void)reset;
	(void)cbContext;

	/* check for dropped samples */
	if (nextSampleNum != 0xffffffff && params->firstSampleNum != nextSampleNum) {
		unsigned int dropped_samples;
		if (nextSampleNum < params->firstSampleNum) {
			dropped_samples = params->firstSampleNum - nextSampleNum;
		} else {
			dropped_samples = UINT_MAX - (params->firstSampleNum - nextSampleNum) + 1;
		}
		fprintf(stderr, WARNPFX "dropped %d samples\n", dropped_samples);
	}
	nextSampleNum = params->firstSampleNum + numSamples;

	j = 0;
	while (numSamples) {
		/* mult-sized chunks */
		lim = numSamples < rate_mult ? numSamples : rate_mult;
		/* help auto vectorization */
		const short *restrict xi_p = &xi[j];
		const short *restrict xq_p = &xq[j];

		for (i = 0; i < lim; i++) {
			float r = ((float)(xi_p[i]));
			float g = ((float)(xq_p[i]));
			phasors[i] = r + g * I;
		}

		j += lim;
		channels_mix_phasors(phasors, lim, rate_mult);
		numSamples -= lim;
	}
}

void sdrplayEventCallback(sdrplay_api_EventT eventId,
			  sdrplay_api_TunerSelectT tuner,
			  sdrplay_api_EventParamsT *params,
			  void *cbContext)
{
	(void)cbContext;

	if (eventId == sdrplay_api_PowerOverloadChange) {
		vprerr("power overload %s event\n", (params->powerOverloadParams.powerOverloadChangeType == sdrplay_api_Overload_Detected) ? "detected" : "corrected");
		sdrplay_api_Update(device.dev, tuner, sdrplay_api_Update_Ctrl_OverloadMsgAck, sdrplay_api_Update_Ext1_None);
	}
	return;
}

int runSdrplayClose(void)
{
	sdrplay_api_ErrT err;

	err = sdrplay_api_ReleaseDevice(&device);
	if (err != sdrplay_api_Success)
		fprintf(stderr, WARNPFX "ReleaseDevice failed: %s\n", sdrplay_api_GetErrorString(err));

	err = sdrplay_api_Close();
	if (err != sdrplay_api_Success) {
		fprintf(stderr, ERRPFX "Close failed: %s\n", sdrplay_api_GetErrorString(err));
		return -2;
	}
	return 0;
}
