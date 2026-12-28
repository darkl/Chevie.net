namespace Chevie;

// SignedBlockMatching.ts (MIT, see PROVENANCE.md).
// Multiplication composes determinant signs in the two-element group.
internal readonly record struct DeterminantTransport(LaurentPolynomial Direct, LaurentPolynomial Reversed)
{
    internal static DeterminantTransport One => new(LaurentPolynomial.One, LaurentPolynomial.Zero);
    internal LaurentPolynomial Total => Direct + Reversed;
    internal DeterminantTransport Multiply(DeterminantTransport other) =>
        new(Direct * other.Direct + Reversed * other.Reversed,
            Direct * other.Reversed + Reversed * other.Direct);
}
