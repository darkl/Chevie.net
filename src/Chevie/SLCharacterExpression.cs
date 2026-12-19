using System.Numerics;

namespace Chevie;

// Adapted from TsChevie's LinearCharacterDescent.ts and DeterminantClassLabels.ts
// (MIT, see PROVENANCE.md).
/// <summary>A symbolic GL(n, q) character restricted to a marked determinant-one class in SL(n, q).</summary>
/// <remarks>
/// <see cref="ClassSplittingIndex"/> counts SL classes in the supplied GL class of determinant one.
/// <see cref="RestrictionIndex"/> counts characters in the restriction of the supplied GL row.
/// When the latter is one, <see cref="IrreducibleValue"/> and <see cref="IrreduciblePSLValue"/>
/// return symbolic expressions. For a split restriction, select a row with <see cref="OrderedConstituent"/>
/// and use <see cref="OrderedSLCharacterExpression.Specialize"/> or
/// <see cref="OrderedSLCharacterExpression.SpecializePSL"/> for an exact value.
/// Both PSL methods require the original row to act trivially on the SL center.
/// </remarks>
public sealed class SLCharacterExpression
{
    /// <summary>The ambient GL expression. For a split restriction this gives the sum of all constituents.</summary>
    public GLCharacterExpression Lift { get; }

    /// <summary>Supplied determinant exponent relative to the chosen class origin.</summary>
    /// <remarks>The caller chooses the origin. Evaluation checks that the label lies between zero
    /// and <see cref="ClassSplittingIndex"/> minus one. The eigenvalue phases alone do not fix it.</remarks>
    public int LabelPower { get; }

    /// <summary>
    /// Entries (q^d − 1)/(q − 1) in dual factor order. Adding any common integer multiple
    /// of this vector to the exponents gives the same restricted character.
    /// </summary>
    public IReadOnlyList<LaurentPolynomial> DeterminantTwist { get; }

    /// <summary>Constructs the ambient expression and retains a relative SL class label.</summary>
    /// <param name="label">A GL Jordan label subject to the determinant-one condition.</param>
    /// <param name="factors">Dual orbit labels in argument order.</param>
    /// <param name="labelPower">Nonnegative class label, checked against the splitting index at the supplied q.</param>
    /// <param name="maximumTerms">Bound on torus choices and on matched points before collection.</param>
    /// <exception cref="ArgumentNullException">The class, factor list or a factor is null.</exception>
    /// <exception cref="ArgumentException">The dual names repeat or the dimensions disagree.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The label is negative or the term bound is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The GL expansion exceeds the term bound.</exception>
    public SLCharacterExpression(GLJordanClass label, IReadOnlyList<GLCharacterFactor> factors,
        int labelPower = 0, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(labelPower);
        LabelPower = labelPower;
        Lift = new GLCharacterExpression(label, factors, maximumTerms);
        var modulus = LaurentPolynomial.Variable - 1;
        DeterminantTwist = Array.AsReadOnly(Lift.Factors.Select(f => f.Modulus.DivideExact(modulus)).ToArray());
    }

    /// <summary>Number of SL classes in the ambient class when its determinant is one.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <returns>The greatest common divisor of q − 1 and all individual Jordan block sizes.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the domain.</exception>
    public int ClassSplittingIndex(BigInteger fieldSize)
    {
        ValidateFieldSize(fieldSize);
        return SplittingIndex(fieldSize);
    }

    private int SplittingIndex(BigInteger fieldSize)
    {
        var order = fieldSize - 1;
        foreach (var p in Lift.Class.Primary)
            foreach (var size in p.Partition)
                order = BigInteger.GreatestCommonDivisor(order, size);
        return (int)order;
    }

    /// <summary>Counts the irreducible constituents of the GL restriction independently of the class.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="exponents">One exponent per dual factor of degree d, taken modulo q^d − 1.</param>
    /// <returns>The order of the determinant twists preserving the dual orbits with their partitions.</returns>
    /// <exception cref="ArgumentNullException">The exponent list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the domain.</exception>
    /// <exception cref="ArgumentException">The exponent count is wrong or the dual orbits are short or overlap.</exception>
    public int RestrictionIndex(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        ValidateFieldSize(fieldSize);
        return CheckedSpectrum(fieldSize, exponents, descendToPSL: false).RestrictionIndex();
    }

    /// <summary>Selects a Whittaker-ordered SL constituent before choosing the field size.</summary>
    /// <param name="order">The declared number h of constituents, checked against <see cref="RestrictionIndex"/> at q.</param>
    /// <param name="index">Zero-based eigenspace index. The Whittaker line fixes index zero.</param>
    /// <param name="determinantPermutation">Zero-based images under translation by 1/h.
    /// List the dual slots in factor order and then in Frobenius order within each factor.</param>
    /// <param name="originPower">Determinant exponent of a Jordan basis for the origin's unipotent part.
    /// Use the same origin as <see cref="LabelPower"/>. Concatenated standard upper Jordan chains
    /// give zero. The returned expression stores the exponent modulo h.</param>
    /// <param name="additiveCharacterSquareClass">Square class of the absolute-trace scale, 1 or −1.</param>
    /// <param name="maximumTerms">Limit on the combined expansion and any remaining prime-field Gauss sum.</param>
    /// <returns>A symbolic SL expression. Specialization checks the exact self-twist and the class label.</returns>
    /// <exception cref="ArgumentNullException">The permutation is null.</exception>
    /// <exception cref="ArgumentException">The permutation fails the cycle, partition or Frobenius checks.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An index, order, square class or term limit is invalid.</exception>
    /// <exception cref="InvalidOperationException">The expansion exceeds the term limit.</exception>
    public OrderedSLCharacterExpression OrderedConstituent(int order, int index,
        IReadOnlyList<int> determinantPermutation, int originPower, int additiveCharacterSquareClass = 1,
        int maximumTerms = 100_000) =>
        new(this, order, index, determinantPermutation, originPower, additiveCharacterSquareClass, maximumTerms);

    /// <summary>Checks the supplied labels and returns the symbolic degree and ordered terms of one SL character.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit in <see cref="GLJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer exponent per factor in <see cref="GLCharacterExpression.Factors"/> order.</param>
    /// <returns>The GL degree and terms, still formal in q and the orbit names.</returns>
    /// <remarks>
    /// The product of the primary norms, each raised to its multiplicity, must be one.
    /// An irreducible restriction takes the same value on every valid relative class label.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is invalid or the class label is outside its fibre.</exception>
    /// <exception cref="ArgumentException">A count, orbit condition or the determinant equation fails.</exception>
    /// <exception cref="NotSupportedException">The restriction splits and requires an individual constituent formula.</exception>
    public (LaurentPolynomial Degree, IReadOnlyList<GLCharacterTerm> Terms) IrreducibleValue(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        RestrictionValue(fieldSize, phases, exponents, descendToPSL: false);

    /// <summary>Returns one symbolic PSL(n, q) character value on a supplied determinant-one representative.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit in <see cref="GLJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer exponent per factor in <see cref="GLCharacterExpression.Factors"/> order.</param>
    /// <returns>The degree and ordered terms of the irreducible restriction, still symbolic in q and the orbit names.</returns>
    /// <remarks>
    /// The SL center has order z = gcd(n, q − 1). Multiplying the representative by a
    /// central scalar c multiplies argument j by c raised to the size of dual partition j.
    /// The center acts trivially precisely when the weighted sum of exponents is divisible
    /// by z. This condition applies even to an empty sum.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is invalid or the class label is outside its fibre.</exception>
    /// <exception cref="ArgumentException">An SL label is invalid or the SL center acts nontrivially.</exception>
    /// <exception cref="NotSupportedException">The restriction splits and requires an individual constituent formula.</exception>
    public (LaurentPolynomial Degree, IReadOnlyList<GLCharacterTerm> Terms) IrreduciblePSLValue(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        RestrictionValue(fieldSize, phases, exponents, descendToPSL: true);

    private (LaurentPolynomial Degree, IReadOnlyList<GLCharacterTerm> Terms) RestrictionValue(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents, bool descendToPSL)
    {
        ValidateMarkedClass(fieldSize, phases);
        if (CheckedSpectrum(fieldSize, exponents, descendToPSL).RestrictionIndex() != 1)
            throw new NotSupportedException("The restriction splits. An individual SL constituent formula is required.");
        return (Lift.Degree, Lift.Terms);
    }

    // Every constituent has the same central action as the original GL row.
    internal GLCharacterSpectrum CheckedSpectrum(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents,
        bool descendToPSL)
    {
        var spectrum = new GLCharacterSpectrum(Lift.Factors, fieldSize, exponents);
        if (descendToPSL)
        {
            var centerOrder = BigInteger.GreatestCommonDivisor(Lift.Class.Dimension, fieldSize - 1);
            if (spectrum.CentralExponent % centerOrder != 0)
                throw new ArgumentException("The SL center must act trivially for descent to PSL.", nameof(exponents));
        }
        return spectrum;
    }

    internal (long Prime, int Exponent) ValidateMarkedClass(BigInteger fieldSize, IReadOnlyList<Rational> phases)
    {
        var field = ValidateFieldSize(fieldSize);
        ValidateClass(fieldSize, phases);
        if (LabelPower >= SplittingIndex(fieldSize))
            throw new ArgumentOutOfRangeException(nameof(LabelPower), "The label is outside the rational class fibre.");
        return field;
    }

    // SpecialLinearSpectrum in TypeACycles.ts. In Q/Z the norm is the sum of the
    // Frobenius conjugates. A single determinant equation links all primary factors.
    private void ValidateClass(BigInteger fieldSize, IReadOnlyList<Rational> phases)
    {
        ArgumentNullException.ThrowIfNull(phases);
        var primary = Lift.Class.Primary;
        if (phases.Count != primary.Count)
            throw new ArgumentException("Supply one phase per primary orbit.", nameof(phases));

        var seen = new HashSet<Rational>();
        var determinant = Rational.Zero;
        for (var i = 0; i < primary.Count; i++)
        {
            var p = primary[i];
            var start = ModuloOne(phases[i]);
            var phase = start;
            for (var j = 0; j < p.Degree; j++)
            {
                if (!seen.Add(phase))
                    throw new ArgumentException("Primary orbits must have full periods and be disjoint.", nameof(phases));
                determinant += p.Multiplicity * phase;
                phase = ModuloOne(fieldSize * phase);
            }
            if (phase != start)
                throw new ArgumentException("The phase is outside its declared field.", nameof(phases));
        }
        if (!determinant.IsInteger)
            throw new ArgumentException("The product of the weighted norms must be one.", nameof(phases));

        static Rational ModuloOne(Rational x)
        {
            var residue = x.Numerator % x.Denominator;
            return new Rational(residue.Sign < 0 ? residue + x.Denominator : residue, x.Denominator);
        }
    }

    // Match the exact integer domain of TsChevie's algebra/FiniteField.ts.
    private static (long Prime, int Exponent) ValidateFieldSize(BigInteger fieldSize)
    {
        if (fieldSize < 2 || fieldSize > (BigInteger.One << 53) - 1)
            throw new ArgumentOutOfRangeException(nameof(fieldSize));
        var q = (long)fieldSize;
        long p = 2;
        if (q % 2 != 0)
        {
            p = 3;
            while (p * p <= q && q % p != 0) p += 2;
            if (p * p > q) return (q, 1);
        }
        var exponent = 0;
        while (q % p == 0)
        {
            q /= p;
            exponent++;
        }
        if (q != 1) throw new ArgumentOutOfRangeException(nameof(fieldSize), "A prime power is required.");
        return (p, exponent);
    }
}
