namespace Chevie;

/// <summary>An exact polynomial in v = √q, including odd powers of v.</summary>
public sealed record SquareRootPolynomial
{
    /// <summary>The polynomial in v. Its coefficient at exponent k multiplies q^(k/2).</summary>
    public LaurentPolynomial InV { get; }

    internal SquareRootPolynomial(LaurentPolynomial inQ, int shift)
    {
        if (inQ.IsZero)
        {
            InV = LaurentPolynomial.Zero;
            return;
        }
        var coefficients = new Rational[checked(2 * (inQ.Degree - inQ.Valuation) + 1)];
        for (var e = inQ.Valuation; e <= inQ.Degree; e++)
            coefficients[2 * (e - inQ.Valuation)] = inQ[e];
        InV = new LaurentPolynomial(coefficients, checked(2 * inQ.Valuation + shift));
    }

    /// <summary>Formats the polynomial in v = √q.</summary>
    public override string ToString() => InV.ToString("v");
}
