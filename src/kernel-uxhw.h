/*
 *	Copyright (c) 2026, Signaloid.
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

#include "kernel.h"

/**
 *	@brief	UxHw kernel for the two-compartment plasma concentration. Sets the input variables,
 *		unless they were read from file, and evaluates the model once. On the Signaloid
 *		platform the inputs are distributions, so this single evaluation gives the
 *		distribution of the concentration.
 *
 *	@param	parameters	: Pointer to the model parameters.
 *	@param	inputVariables	: Array of size `kInputDistributionIndexMax`, filled by this function
 *				  unless inputs are read from file.
 *	@return	double		: Plasma concentration C(t) in mg/L, a distribution on the Signaloid platform.
 */
double
calculateTwocptConcentrationUxHw(
	const KernelParameters *    parameters,
	double *                    inputVariables);
