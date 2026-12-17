/*
 *	Copyright (c) 2023-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#pragma once

#include <stdbool.h>
#include <stddef.h>

/*
 *	Input distribution indices for the input array.
 *
 *	Two-compartment model inputs: CL, V1, Q, V2, ka.
 */
typedef enum
{
	kInputDistributionIndexCL = 0,      /* Clearance (L/h) */
	kInputDistributionIndexV1,          /* Central volume (L) */
	kInputDistributionIndexQ,           /* Inter-compartmental clearance (L/h) */
	kInputDistributionIndexV2,          /* Peripheral volume (L) */
	kInputDistributionIndexKa,          /* Absorption rate constant (1/h) */
	kInputDistributionIndexMax,         /* Sentinel: total number of input distributions = 5 */
} InputDistributionIndex;

/*
 *	Output distribution indices.
 *	-S 0: Two-compartment plasma concentration.
 */
typedef enum
{
	kOutputDistributionIndexTwocpt = 0,     /* Two-compartment PK: plasma C(t) */
	kOutputDistributionIndexMax,            /* Sentinel: total number of outputs = 1 */
} OutputDistributionIndex;

/*
 *	Default distribution parameters for each input variable.
 *
 *	Two-compartment PK model defaults (lognormal distributions):
 *	Illustrative population PK parameter values for a two-compartment oral model.
 *	Lognormal(mu, sigma) where mu = log(median), sigma = coefficient of variation on log-scale.
 */
#define kDefaultCLLogMean   (2.302585)      /* log(10.0) — CL ~ 10 L/h */
#define kDefaultCLLogSd     (0.25)
#define kDefaultV1LogMean   (3.555348)      /* log(35.0) — V1 ~ 35 L */
#define kDefaultV1LogSd     (0.25)
#define kDefaultQLogMean    (2.708050)      /* log(15.0) — Q ~ 15 L/h */
#define kDefaultQLogSd      (0.25)
#define kDefaultV2LogMean   (4.653960)      /* log(105.0) — V2 ~ 105 L */
#define kDefaultV2LogSd     (0.25)
#define kDefaultKaLogMean   (0.916291)      /* log(2.5) — ka ~ 2.5 1/h */
#define kDefaultKaLogSd     (0.25)

/**
 *	@brief	Model parameters consumed by the kernels. The caller populates it from the
 *		command-line arguments, so the kernels do not depend on the demo's
 *		command-line argument struct.
 */
typedef struct
{
	double  dose;                                           /* Dose amount (mg) */
	double  timePoint;                                      /* Observation time (h) */
	double  inputVariables[kInputDistributionIndexMax];     /* Fixed scalar overrides of the PK parameters */
	bool    isInputVariableSet[kInputDistributionIndexMax]; /* Whether each PK parameter is overridden */
	bool    isInputFromFileEnabled;                         /* Whether the inputVariables argument of the kernels was read from file */
} KernelParameters;

/**
 *	@brief	Set the input variables. Each PK parameter takes its fixed override from `kernelParameters`
 *		when one is set, and otherwise a lognormal distribution from `UxHwDoubleLognormalDist()`.
 *		On the Signaloid platform that call returns a distribution. In a native build, the UxHw
 *		compatibility layer returns one random sample from it.
 *
 *	@param	kernelParameters	: Pointer to the model parameters (provides the PK parameter overrides).
 *	@param	inputVariables		: Array of size `kInputDistributionIndexMax` to fill.
 */
void
setInputVariables(
	const KernelParameters *    kernelParameters,
	double *                    inputVariables);

/**
 *	@brief	Plasma concentration of the two-compartment oral absorption model at the observation
 *		time, from the analytical solution in `twocpt.c`. The UxHw and Monte Carlo kernels
 *		share this function.
 *
 *	@param	kernelParameters	: Pointer to the model parameters (provides the dose and the time point).
 *	@param	inputVariables		: The PK parameters CL, V1, Q, V2 and ka, indexed by `InputDistributionIndex`.
 *	@return	double			: Plasma concentration C(t) in mg/L.
 */
double
calculateTwocptConcentration(
	const KernelParameters *    kernelParameters,
	double *                    inputVariables);

/**
 *	@brief	UxHw-mode calculation kernel. Sets the input variables (unless they are read from file) and
 *		computes the selected output(s) once. Inputs are distributions in UxHw mode, so the
 *		single execution propagates them. Writes per-output results into `outputVariables` and
 *		the selected output into `monteCarloOutputSamples[0]`.
 *
 *	@param	parameters		: Pointer to the model parameters (dose, time point, PK parameter overrides
 *					and whether the `inputVariables` argument has already been read from file).
 *	@param	inputVariables		: Array of size `kInputDistributionIndexMax`, filled by this function
 *					unless inputs are read from file.
 *	@param	outputVariables		: Array of size `kOutputDistributionIndexMax` to fill.
 *	@param	monteCarloOutputSamples	: Single-element array for the selected output.
 */
void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	double *                    inputVariables,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);

/**
 *	@brief	Monte Carlo calculation kernel. Runs `numberOfMonteCarloIterations` iterations. Each
 *		iteration samples the inputs and computes the selected output, which is stored in
 *		`monteCarloOutputSamples`.
 *
 *	@param	parameters			: Pointer to the model parameters (dose, time point and PK parameter overrides).
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo iterations to run.
 *	@param	inputVariables			: Array of size `kInputDistributionIndexMax` used as scratch space.
 *	@param	outputVariables			: Array of size `kOutputDistributionIndexMax` to fill.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles to fill.
 */
void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      numberOfMonteCarloIterations,
	double *                    inputVariables,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);
