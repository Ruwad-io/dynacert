# Exact Fourier contact certificates

Use torus_contact on the parameterized torus θ′=a(θ)ω with observable ψ. Supply speed and observable as lists of [integer_mode, real, imaginary] for exp(i k·θ). Include both conjugates. All coefficients are rational strings or integers. The sufficient speed test subtracts the sum of absolute real and imaginary parts of nonconstant coefficients from the mean and requires strict positivity. Failure of that test is inconclusive.

The rows of omega give the coordinates of the components of ω in an assumed rationally independent real basis. For a rational vector use one column. For example [[1,0],[0,1]] can represent (1,√2). The caller must guarantee independence of the basis. No numerical small-divisor threshold is used. active_rank is the rational rank of the modes in a and ψ, flow_rank the rank of their images k·ω.

~~~json
{"omega":[[1]],"speed":[[[0],2,0],[[1],"1/2",0],[[-1],"1/2",0]],"observable":[[[1],0,"1/2"],[[-1],0,"-1/2"]]}
~~~

The witness h represents Dg with D=ω·∂θ. Resonant coefficients including the mean must vanish. Given an output, pass its witness array back as the additional input field witness for direct verification using exact products. An empty array also counts as a supplied witness.

* contact proves ψ+a h=s constant. Recover g by dividing each nonzero coefficient by i(k·ω). The value s is the maximum over trigonometric polynomials g of the minimum of ψ+aDg. The degree is the minimum contact degree in the ambient angle coordinates.
* limit_only proves that the supremum is approached but never attained in finite degree. This verdict requires equality of the two ranks. It does not decide equality of a specified threshold with the supremum.
* no_constant_residual excludes only the constant identity. With active resonances a smaller nonconstant minimum can still be attained.

For the proof, average on the active torus with density proportional to 1/a. In the nonresonant case set c=mean(ψ/a)/mean(1/a). Approximate (c−ψ)/a uniformly by finite sums on the active lattice with the mean removed, then integrate the nonconstant modes by D. The minimum approaches c. Even if the ambient flow has other resonances, equality would force a constant residual by the full-support weighted average. Any constant identity implies contact by this same average.

For any identity the support of h lies in the convex hull of supp ψ and zero. In each direction the largest weight in a product is the sum of the largest weights, since the two exposed Laurent polynomials have nonzero product. The weight of the speed is at least zero. In particular the ℓ¹ degree is bounded by that of ψ. For a nonconstant real remainder R the lexicographically largest mode of a correction u is forced to be max supp R minus max supp a. It must be positive in lex order, nonresonant and within the degree bound. Subtract the forced pair by adding a times the correction to R. The leading mode strictly decreases in a finite set. Every failure gives a partial h with an obstruction on ψ+a h. Verification needs only this product and the forced mode test, since the difference with any hypothetical solution would obey the same degree and resonance restrictions. Constants are handled directly.
