using System.Numerics;

namespace Chevie;

/// <summary>A symbolic ordinary character of PGU(n, q) evaluated using a marked GU(n, q) lift.</summary>
/// <remarks>
/// The expression is conditional on a trivial central character and the declared scalar stabilizer.
/// Multiplying every eigenvalue by a norm-one scalar c multiplies argument j by c raised to
/// <see cref="ScalarWeights"/>[j]. Under the central-character condition these factors cancel
/// in each term. The GU coefficients and degree therefore descend unchanged.
/// </remarks>
public sealed class PGUCharacterExpression
{
    /// <summary>The GU expression with the supplied class, dual factors and orbit conditions.</summary>
    public GUCharacterExpression Lift { get; }

    /// <summary>Required order of the norm-one scalars preserving the spectrum with its Jordan partitions.</summary>
    public int ScalarOrder { get; }

    /// <summary>Dual partition sizes in factor order, giving the exponents of the common scalar.</summary>
    public IReadOnlyList<int> ScalarWeights { get; }

    /// <summary>The modulus q + 1 of the trivial central-character condition.</summary>
    public LaurentPolynomial ScalarModulus { get; } = LaurentPolynomial.Variable + 1;

    /// <summary>The degree of the descending character.</summary>
    public LaurentPolynomial Degree => Lift.Degree;

    /// <summary>The ordered GU terms on the supplied lift, with no scalar stabilizer multiplier.</summary>
    public IReadOnlyList<GUCharacterTerm> Terms => Lift.Terms;

    /// <summary>Builds the projective expression and records its scalar conditions without choosing q.</summary>
    /// <param name="label">A rational Jordan class representing a GU lift.</param>
    /// <param name="factors">The dual orbit labels of the GU character, in argument order.</param>
    /// <param name="scalarOrder">A positive divisor of n. Realization of this order depends on the actual eigenvalues.</param>
    /// <param name="maximumTerms">Bound on the GU torus expansion and matches before cancellation.</param>
    /// <remarks>
    /// Construction checks divisibility of the scalar order and validates the GU labels.
    /// Use <see cref="ValidateCharacterExponents"/> for the character conditions at a supplied q.
    /// Use <see cref="ValidateLift"/> to check the scalar order on supplied rational phases.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, factor list or a factor is null.</exception>
    /// <exception cref="ArgumentException">Dual names repeat or their weighted sizes do not fill the dimension.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The scalar order is invalid or the term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The GU expansion exceeds the term limit.</exception>
    public PGUCharacterExpression(GUJordanClass label, IReadOnlyList<GUCharacterFactor> factors,
        int scalarOrder, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        if (scalarOrder < 1 || label.Dimension % scalarOrder != 0)
            throw new ArgumentOutOfRangeException(nameof(scalarOrder), "The scalar order must be a positive divisor of n.");
        ScalarOrder = scalarOrder;
        Lift = new GUCharacterExpression(label, factors, maximumTerms);
        ScalarWeights = Array.AsReadOnly(Lift.Factors.Select(f => f.Multiplicity).ToArray());
    }

    /// <summary>Checks full and disjoint dual orbits and triviality on the GU center for supplied exponents.</summary>
    /// <remarks>
    /// The caller supplies a prime power q. Each dual orbit must have its full period under
    /// multiplication by −q. The central exponent uses the supplied residues weighted by
    /// partition size, including for even periods. This check is independent of the class.
    /// </remarks>
    /// <param name="fieldSize">The supplied q must be at least two. This check assumes it is a prime power.</param>
    /// <param name="exponents">One integer in <see cref="GUCharacterExpression.Factors"/> order for each
    /// dual factor, taken modulo q^d − (−1)^d for period d.</param>
    /// <exception cref="ArgumentNullException">The exponent list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is below two.</exception>
    /// <exception cref="ArgumentException">The exponent count differs from the factor count, a dual orbit
    /// is short or overlaps another, or the weighted sum is nonzero modulo q + 1.</exception>
    public void ValidateCharacterExponents(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        var spectrum = Lift.Expansion.CheckedSpectrum(fieldSize, exponents);
        if (spectrum.CentralExponent % (fieldSize + 1) != 0)
            throw new ArgumentException("The GU character must be trivial on the center to descend to PGU.", nameof(exponents));
    }

    /// <summary>Checks the signed primary orbits and the norm-one scalar stabilizer of the marked lift.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">One supplied rational phase modulo one per orbit in <see cref="GUJordanClass.Primary"/> order.</param>
    /// <remarks>
    /// Each phase must have its exact declared period under multiplication by −q. The
    /// stabilizer counts only norm-one scalars preserving every Jordan partition. This
    /// checks the class independently of the character and leaves the expression symbolic.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The phase list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is invalid.</exception>
    /// <exception cref="ArgumentException">The phase count, signed periods, orbit separation or scalar order is invalid.</exception>
    public void ValidateLift(BigInteger fieldSize, IReadOnlyList<Rational> phases)
    {
        TypeAClassPhases.ValidateFieldSize(fieldSize);
        var spectrum = TypeAClassPhases.Spectrum(Lift.Class.Data, fieldSize, phases);

        // ScalarStabilizer.ts (MIT, see PROVENANCE.md). Every symmetry sends the
        // first point to another marked point. Test these shifts directly in Q/Z.
        var first = spectrum.Keys.First();
        var order = 0;
        foreach (var target in spectrum.Keys)
        {
            var shift = target - first;
            if (!((fieldSize + 1) * shift).IsInteger) continue;
            if (spectrum.All(pair =>
                spectrum.TryGetValue(TypeAClassPhases.ModuloOne(pair.Key + shift), out var other) &&
                pair.Value.Partition.SequenceEqual(other.Partition))) order++;
        }
        if (order != ScalarOrder)
            throw new ArgumentException("The lift has a different norm-one scalar stabilizer order.", nameof(phases));
    }
}
