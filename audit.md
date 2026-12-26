# Checks and limitations

## Model checks

- The bare rates are the squares of the contact amplitudes times a common scale. At fixed carrier their mixed sine coefficient has the same sign for j = k and j = k + 1. Reversing the one-sided kernel changes the ordering of profiles. The independent finite calculation uses the physical distances directly.
- For m = 1 there are two translated vertices per emitter and the optimum is 1/2. The binomial profile shows feasibility at every order. The unit-sum convention fixes the peak in-phase rate. Changing to a fixed sum of squares changes this problem substantially.
- A common phase detuning differs from independent placement errors. The order condition alone supplies no lower bound on the width of a useful frequency window. The model takes the weak coupling limit for each finite geometry.

## Proof checks

- The spectral multiplier vanishes for a center tending to either edge in scaled coordinates. At the limiting frequency endpoints use continuity from the forbidden open arc. For the sign kernel, distant diffuse contacts cannot be discarded by bounding its entries alone. The flux estimate bounds the alternating cumulative sum in square norm. Applying it before taking the window limit prevents an unaccounted alternating integration constant.
- Closing the Fourier gap by sharp truncation can induce negative coefficients. The smooth cutoff proof first uses that the Fourier series vanishes at both endpoints. Its positive correction uses convolution in the index variable. The finite construction corrects errors separately, using a polynomial of degree at most twice floor(N/4), which works for odd m as well. The design is scaled by the central binomial probability before taking the limit.
- In the three-class bound, h(d) ceases to increase beyond 1/6. The separate linear loss estimate covers that range. The first two deficits are below 0.043 and 0.07. For their sum at 0.084 the separated-peak contradiction still has margin above 0.0024. The last quadratic estimate is strictly negative for every positive sum up to that threshold.
- In the trial at t = 1/6 the coefficient at index −4 is zero. At −1 the denominator is positive. The two infinite tails decay quadratically. The partial fraction integral uses the short arc, avoiding the pole at −1.

## Computational scope

The JSON rows give primitive integer arrays. Dividing each by its sum produces the trial. For m from 1 through 7 the exact program enumerates 2, 5, 10, 27, 56, 156 and 330 vertices, respectively. It checks all ordered pairs. The independent program uses signed minors without the odd-gap filter, then the full sine matrix. There are 42 malformed or incorrect data tests and six admissible diagonal replacements that fail to achieve the independent maximum.

For the infinite trial, 192-bit balls bracket the coefficient constant A from page 8. Each retained weight is rounded down in units of 10^−26. The sum of the dropped product masses, including rounding, is one minus the product of the retained sums. Multiplication by the sign kernel cannot amplify this absolute error. The enclosure is [0.2641503537, 0.2641514054]. A separate frequency integral agrees with the closed expression on page 12.

These finite checks rely on the proofs of the vertex characterization and the trial masses. They cannot verify the analytic limit or determine the sharp independent optimum.
