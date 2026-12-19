using System.Numerics;

namespace Chevie;

// Adapted from TsChevie's UnitaryCharacterDescent.ts and DeterminantClassLabels.ts
// (MIT, see PROVENANCE.md).
/// <summary>A symbolic GU(n, q) character restricted to a marked determinant-one class in SU(n, q).</summary>
/// <remarks>
/// <see cref="ClassSplittingIndex"/> counts SU classes in the supplied GU class of determinant one.
/// <see cref="RestrictionIndex"/> counts characters in the restriction of the supplied GU row.
/// <see cref="IrreducibleValue"/> and <see cref="IrreduciblePSUValue"/> require restriction
/// index one. Descent to PSU also requires trivial action of the SU center.
/// A class may split even when the character restricts irreducibly. Construction retains
/// the formal labels. <see cref="IrreducibleValue"/> checks both the determinant and
/// the restriction index at the supplied field size.
/// </remarks>
public sealed class SUCharacterExpression
{
    /// <summary>The ambient GU expression. For a split restriction this gives the sum of all constituents.</summary>
    public GUCharacterExpression Lift { get; }

    /// <summary>Supplied determinant exponent relative to the chosen class origin.</summary>
    /// <remarks>The caller chooses the origin. Evaluation checks that the label lies between zero
    /// and <see cref="ClassSplittingIndex"/> minus one. The eigenvalue phases alone do not fix it.</remarks>
    public int LabelPower { get; }

    /// <summary>
    /// Entries (−1)^(d−1) (q^d − (−1)^d)/(q + 1) in dual factor order. Adding any common integer multiple
    /// of this vector to the exponents gives the same restricted character.
    /// </summary>
    public IReadOnlyList<LaurentPolynomial> DeterminantTwist { get; }

    /// <summary>Constructs the ambient expression and retains a relative SU class label.</summary>
    /// <param name="label">A GU Jordan label subject to the determinant-one condition.</param>
    /// <param name="factors">Dual orbit labels in argument order.</param>
    /// <param name="labelPower">Nonnegative class label, checked against the splitting index at the supplied q.</param>
    /// <param name="maximumTerms">Bound on torus choices and on matched points before collection.</param>
    /// <exception cref="ArgumentNullException">The class, factor list or a factor is null.</exception>
    /// <exception cref="ArgumentException">The dual names repeat or the dimensions disagree.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The label is negative or the term bound is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The GU expansion exceeds the term bound.</exception>
    public SUCharacterExpression(GUJordanClass label, IReadOnlyList<GUCharacterFactor> factors,
        int labelPower = 0, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(labelPower);
        LabelPower = labelPower;
        Lift = new GUCharacterExpression(label, factors, maximumTerms);
        var modulus = LaurentPolynomial.Variable + 1;
        DeterminantTwist = Array.AsReadOnly(Lift.Factors.Select(f =>
            (f.Degree % 2 == 0 ? -f.Modulus : f.Modulus).DivideExact(modulus)).ToArray());
    }

    /// <summary>Number of SU classes in the ambient class when its determinant is one.</summary>
    /// <remarks>This count depends only on q and the block sizes. It does not test the determinant.</remarks>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <returns>The greatest common divisor of q + 1 and all individual Jordan block sizes.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the domain.</exception>
    public int ClassSplittingIndex(BigInteger fieldSize)
    {
        TypeAClassPhases.ValidateFieldSize(fieldSize);
        return TypeAClassPhases.SplittingIndex(Lift.Class.Data, fieldSize);
    }

    /// <summary>Counts the irreducible constituents of the GU restriction independently of the class.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="exponents">One exponent per dual factor of degree d, taken modulo q^d − (−1)^d.</param>
    /// <returns>The order of the determinant twists preserving the dual orbits with their partitions.</returns>
    /// <exception cref="ArgumentNullException">The exponent list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the domain.</exception>
    /// <exception cref="ArgumentException">The exponent count is wrong or the dual orbits are short or overlap.</exception>
    public int RestrictionIndex(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        TypeAClassPhases.ValidateFieldSize(fieldSize);
        return Lift.Expansion.CheckedSpectrum(fieldSize, exponents).RestrictionIndex();
    }

    /// <summary>Returns the symbolic degree and ordered terms of an irreducible GU restriction to SU.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit in <see cref="GUJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer exponent per factor in <see cref="GUCharacterExpression.Factors"/> order.</param>
    /// <returns>The GU degree and terms, still formal in q and the orbit names.</returns>
    /// <remarks>
    /// The signed orbit products raised to their Jordan multiplicities must multiply to one.
    /// The value is constant across the valid relative class labels for an irreducible restriction.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size or relative class label is invalid.</exception>
    /// <exception cref="ArgumentException">An orbit, input count or determinant condition fails.</exception>
    /// <exception cref="NotSupportedException">A nontrivial determinant twist fixes the row and the restriction splits.</exception>
    public (LaurentPolynomial Degree, IReadOnlyList<GUCharacterTerm> Terms) IrreducibleValue(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        RestrictionValue(fieldSize, phases, exponents, descendToPSU: false);

    /// <summary>Returns an irreducible SU restriction on a PSU class given by a determinant-one lift.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit of the lift in <see cref="GUJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer exponent per dual factor in <see cref="GUCharacterExpression.Factors"/> order.</param>
    /// <returns>The symbolic GU degree and ordered terms, independent of the choice of SU lift.</returns>
    /// <remarks>
    /// The SU center has order z = gcd(n, q + 1). Multiplying the lift by a central scalar c
    /// multiplies argument j by c raised to the size of dual partition j. The weighted sum
    /// of exponents must vanish modulo z, even when the expression has no terms.
    /// Keep the relative class label fixed when translating all phases by a multiple of 1/z.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size or relative class label is invalid.</exception>
    /// <exception cref="ArgumentException">An SU label is invalid or the SU center acts nontrivially.</exception>
    /// <exception cref="NotSupportedException">The restriction splits and requires an individual constituent formula.</exception>
    public (LaurentPolynomial Degree, IReadOnlyList<GUCharacterTerm> Terms) IrreduciblePSUValue(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        RestrictionValue(fieldSize, phases, exponents, descendToPSU: true);

    private (LaurentPolynomial Degree, IReadOnlyList<GUCharacterTerm> Terms) RestrictionValue(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents, bool descendToPSU)
    {
        TypeAClassPhases.ValidateDeterminantOne(Lift.Class.Data, fieldSize, phases, LabelPower);
        var spectrum = Lift.Expansion.CheckedSpectrum(fieldSize, exponents);
        if (descendToPSU)
        {
            var centerOrder = BigInteger.GreatestCommonDivisor(Lift.Class.Dimension, fieldSize + 1);
            if (spectrum.CentralExponent % centerOrder != 0)
                throw new ArgumentException("The SU center must act trivially for descent to PSU.", nameof(exponents));
        }
        if (spectrum.RestrictionIndex() != 1)
            throw new NotSupportedException("The restriction splits. An individual SU constituent formula is required.");
        return (Lift.Degree, Lift.Terms);
    }
}
