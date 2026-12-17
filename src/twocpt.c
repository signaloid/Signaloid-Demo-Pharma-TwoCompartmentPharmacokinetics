/*
 *	Copyright (c) 2024-2026, Signaloid.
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
 *
 *	The two-compartment solution in this file follows the Torsten library
 *	(https://github.com/metrumresearchgroup/Torsten), which is distributed
 *	under the following license:
 *
 *	Copyright (c) 2015--2021, Torsten Developers and their Assignees
 *	All rights reserved.
 *
 *	Redistribution and use in source and binary forms, with or without
 *	modification, are permitted provided that the following conditions are
 *	met:
 *
 *	1. Redistributions of source code must retain the above copyright
 *	notice, this list of conditions and the following disclaimer.
 *
 *	2. Redistributions in binary form must reproduce the above copyright
 *	notice, this list of conditions and the following disclaimer in the
 *	documentation and/or other materials provided with the distribution.
 *
 *	3. Neither the name of the copyright holder nor the names of its
 *	contributors may be used to endorse or promote products derived from
 *	this software without specific prior written permission.
 *
 *	THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 *	"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 *	LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
 *	A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
 *	HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
 *	SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
 *	LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
 *	DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
 *	THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 *	(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 *	OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#include <math.h>
#include "twocpt.h"

/*
 *	Two-compartment oral absorption PK model — analytical tri-exponential solution.
 *
 *	This follows the closed-form two-compartment solution with first-order absorption in the
 *	Torsten library [1, 2], `Pred1_twoCpt` in `stan/math/torsten/PKModel/Pred/Pred1_twoCpt.hpp`,
 *	restricted to a single oral dose at time zero. The closed-form solution avoids numerical ODE
 *	integration and is exact for the linear two-compartment system with first-order absorption.
 *
 *	Compartment model:
 *
 *	  Gut --ka--> Central --k12--> Peripheral
 *	                 |    <--k21--
 *	                k10
 *	                 |
 *	                 v
 *	            Elimination
 *
 *	Micro-rate constants:
 *	  k10 = CL / V1		(elimination rate from central compartment)
 *	  k12 = Q  / V1		(transfer rate central -> peripheral)
 *	  k21 = Q  / V2		(transfer rate peripheral -> central)
 *
 *	The system eigenvalues alpha and beta are the roots of:
 *	  lambda^2 - (k10 + k12 + k21) * lambda + k10 * k21 = 0
 *
 *	Plasma concentration C(t) for a single oral dose D with absorption rate ka:
 *
 *	  C(t) = (D * ka / V1) * [ A / (ka - alpha) * (exp(-alpha*t) - exp(-ka*t))
 *	                          + B / (ka - beta)  * (exp(-beta*t)  - exp(-ka*t)) ]
 *
 *	where:
 *	  A = (alpha - k21) / (alpha - beta)
 *	  B = (beta  - k21) / (beta  - alpha) = 1 - A
 *
 *	UxHw propagation note:
 *	  On the Signaloid platform, each input parameter (CL, V1, Q, V2, ka) carries a full probability
 *	  distribution. All arithmetic operations (+, -, *, /, sqrt, exp) automatically propagate these
 *	  distributions. No special API calls are needed beyond the initial distribution assignment. In
 *	  MC mode, the same code operates on scalar samples.
 *	  See: https://docs.signaloid.io/docs/uxhw-api/
 *
 *	References:
 *	  [1] Torsten, a library of C++ functions that support applications of Stan in pharmacometrics,
 *	      Metrum Research Group. https://github.com/metrumresearchgroup/Torsten
 *	  [2] C. C. Margossian, Y. Zhang and W. R. Gillespie, "Flexible and efficient Bayesian
 *	      pharmacometrics modeling using Stan and Torsten, Part I," CPT: Pharmacometrics &
 *	      Systems Pharmacology 11(9), 1151-1169, 2022.
 */
void
twocptAnalyticalSolve(
	double      CL,
	double      V1,
	double      Q,
	double      V2,
	double      ka,
	double      dose,
	double      timePoint,
	double *    concentrationOut)
{
	/*
	 *	Compute micro-rate constants from clearance and volume parameters.
	 *	Standard PK parameterisation: k10 = CL/V1, k12 = Q/V1, k21 = Q/V2.
	 *
	 *	On the Signaloid platform, these divisions propagate the distributions of the inputs
	 *	(CL, V1, Q, V2) into the micro-rate constants automatically.
	 */
	double  k10 = CL / V1;
	double  k12 = Q / V1;
	double  k21 = Q / V2;

	/*
	 *	Compute eigenvalues of the two-compartment system via the quadratic formula.
	 *	The characteristic equation is:
	 *	  lambda^2 - (k10 + k12 + k21) * lambda + k10 * k21 = 0
	 *
	 *	Let sumRates = k10 + k12 + k21 (sum of all micro-rates).
	 *	The discriminant is, algebraically:
	 *	  sumRates^2 - 4 * k10 * k21  ==  (k10 + k12 - k21)^2 + 4 * k12 * k21.
	 *	alpha = (sumRates + sqrt(discriminant)) / 2  (faster eigenvalue)
	 *	beta  = (sumRates - sqrt(discriminant)) / 2  (slower eigenvalue)
	 *
	 *	On the Signaloid platform, sqrt() on a distributional value propagates its distribution
	 *	through the square-root operation.
	 *
	 *	We evaluate the discriminant in the right-hand (sum-of-squares) form. It is
	 *	manifestly non-negative for physiological (positive) rate constants — a square
	 *	plus a positive product — so the eigenvalues are always real and distinct. Under
	 *	distributional propagation with an independent representation, the
	 *	left-hand subtraction form sumRates^2 - 4*k10*k21 tracks its two terms without
	 *	their true correlation and can produce spurious negative mass in the tails, which
	 *	would make sqrt() return NaN. The sum-of-squares form cannot go negative.
	 */
	double  sumRates            = k10 + k12 + k21;
	double  discriminant        = (k10 + k12 - k21) * (k10 + k12 - k21) + 4.0 * k12 * k21;
	double  sqrtDiscriminant    = sqrt(discriminant);

	double  alpha   = (sumRates + sqrtDiscriminant) / 2.0;
	double  beta    = (sumRates - sqrtDiscriminant) / 2.0;

	/*
	 *	Compute macro-constants A and B for the bi-exponential disposition.
	 *
	 *	  A = (alpha - k21) / (alpha - beta)
	 *	  B = (beta  - k21) / (beta  - alpha) = 1 - A
	 *
	 *	These partition the dose between the fast (alpha) and slow (beta) disposition phases.
	 *
	 *	Note: alpha - beta equals sqrtDiscriminant exactly, by construction
	 *	(alpha, beta = (sumRates +/- sqrtDiscriminant) / 2). We therefore divide by
	 *	sqrtDiscriminant directly rather than by the reconstructed difference (alpha - beta).
	 *	Under an independent distributional representation the subtraction (alpha - beta)
	 *	loses the perfect anti-correlation between the two eigenvalues, so its distribution
	 *	straddles zero and 1/(alpha - beta) blows up to non-finite mass. sqrtDiscriminant is a
	 *	single, strictly-positive quantity that stays well-behaved. The forms are
	 *	mathematically identical and A + B = 1 still holds:
	 *	  A = (alpha - k21) / sqrtDiscriminant
	 *	  B = (k21 - beta)  / sqrtDiscriminant   (= (beta - k21) / (beta - alpha))
	 */
	double  A   = (alpha - k21) / sqrtDiscriminant;
	double  B   = (k21 - beta) / sqrtDiscriminant;

	/*
	 *	Compute the tri-exponential plasma concentration at timePoint.
	 *	For oral dosing with first-order absorption:
	 *
	 *	  C(t) = (D * ka / V1) * [ A/(ka-alpha) * (e^{-alpha*t} - e^{-ka*t})
	 *	                          + B/(ka-beta)  * (e^{-beta*t}  - e^{-ka*t}) ]
	 *
	 *	On the Signaloid platform, exp() on distributional arguments propagates their
	 *	distributions through the exponential, and the subsequent multiplications and
	 *	additions combine the distributions via distributional arithmetic.
	 */
	double  expAlphaT   = exp(-alpha * timePoint);
	double  expBetaT    = exp(-beta * timePoint);
	double  expKaT      = exp(-ka * timePoint);

	double  prefactor   = dose * ka / V1;
	double  termAlpha   = A / (ka - alpha) * (expAlphaT - expKaT);
	double  termBeta    = B / (ka - beta) * (expBetaT - expKaT);

	*concentrationOut = prefactor * (termAlpha + termBeta);

	return;
}
