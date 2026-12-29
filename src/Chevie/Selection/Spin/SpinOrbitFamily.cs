using System.Numerics;

namespace Chevie;

/// <summary>One signed return type, optionally refined by a quadratic character.</summary>
public readonly record struct SpinOrbitPool
{
    /// <summary>Least positive period of the four-element set.</summary>
    public int Degree { get; }
    /// <summary>+1 returns to y, −1 to μ/y, before the exchange sign.</summary>
    public int Sign { get; }
    /// <summary>Negate the return and join the two sides into one primary of degree 2d.</summary>
    public bool Exchanged { get; }
    /// <summary>Quadratic sign on the vector primary, or null on an unrefined dual orbit.</summary>
    public int? QuadraticSign { get; }

    internal SpinOrbitPool(int degree, int sign, bool exchanged, int? quadraticSign) =>
        (Degree, Sign, Exchanged, QuadraticSign) = (degree, sign, exchanged, quadraticSign);

    internal SpinOrbitPool WithSign(int quadraticSign) => new(Degree, Sign, Exchanged, quadraticSign);

    // A separate return changes square class under negation precisely when
    // q^d − sign is 2 mod 4. For a joined return take the character in degree 2d.
    internal int NegationSign(int minusOneSign) => SpinField.NegationSign(Degree, Sign, minusOneSign);

    internal int? RequiredSign(int minusOneSign)
    {
        var change = NegationSign(minusOneSign);
        return Exchanged ? -change : change == -1 ? 1 : null;
    }
}

/// <summary>One ordered cyclic coordinate with partitions on y and −y.</summary>
public sealed class SpinOrbitCoordinate
{
    /// <summary>Input name k1, k2, … on dual profiles or x1, x2, … on vector profiles.</summary>
    public string Name { get; }
    /// <summary>Frobenius return and quadratic mark.</summary>
    public SpinOrbitPool Pool { get; }
    /// <summary>Residue modulus qᵈ − s for return sign s.</summary>
    public LaurentPolynomial Modulus { get; }
    /// <summary>Partition on the chosen side, possibly empty on separate returns.</summary>
    public IReadOnlyList<int> First { get; }
    /// <summary>Partition on the negative side, equal to the first on exchanged returns.</summary>
    public IReadOnlyList<int> Second { get; }
    /// <summary>True when the residue must strictly exceed the preceding residue in the same pool.</summary>
    public bool Increasing { get; }
    internal string Label { get; }
    internal int Comparison { get; }

    internal SpinOrbitCoordinate(SpinOrbitPool pool, Bipartition pair, int index, bool increasing)
    {
        (Pool, Increasing) = (pool, increasing);
        Name = OrdinaryCharacterSelector.Name(pool.QuadraticSign.HasValue ? 'x' : 'k', index);
        Modulus = LaurentPolynomial.Variable.Pow(pool.Degree) - pool.Sign;
        First = Array.AsReadOnly(pair.Positive);
        Second = pool.Exchanged ? First : Array.AsReadOnly(pair.Negative);
        var kind = pool.Sign == 1 ? "GL" : "U";
        var exchange = pool.Exchanged ? "*" : "";
        var parts = PartitionLabels.Cycles(pair.Positive) + "|" + PartitionLabels.Cycles(pair.Negative);
        Label = FormattableString.Invariant($"{kind}{pool.Degree}{exchange}[{parts}]");
        Comparison = CompareParts(First, Second);
    }

    // Both signed fixed forms and four-set coordinates use the first
    // differing part, then length. Preserve the actual difference.
    internal static int CompareParts(IReadOnlyList<int> left, IReadOnlyList<int> right)
    {
        for (var i = 0; i < Math.Min(left.Count, right.Count); i++)
            if (left[i] != right[i]) return left[i] - right[i];
        return left.Count - right.Count;
    }
}

/// <summary>A decorated orbit profile in native order, before fixed factors and central conditions.</summary>
public sealed class SpinOrbitFamily
{
    /// <summary>Catalog supplying the field branch and covering sign.</summary>
    public SpinOrbitCatalog Catalog { get; }
    /// <summary>Stable profile ID scoped to the orbit catalog, distinct from ordinary character and class IDs.</summary>
    public string Id { get; }
    /// <summary>Ordered GL and U return labels. A star denotes an exchange.</summary>
    public string Label { get; }
    /// <summary>Rank reserved for the exceptional pair satisfying y² = −μ.</summary>
    public int OppositeSize { get; }
    /// <summary>First nonzero partition comparison under simultaneous negation, or zero for equal sides.</summary>
    public int SideComparison { get; }
    /// <summary>Number of planes reversed by matching a negation-invariant profile, including the exceptional pair.</summary>
    public int NegationReversals { get; }
    /// <summary>Free four-element sets with ordered, immutable decorations.</summary>
    public IReadOnlyList<SpinOrbitCoordinate> Coordinates { get; }
    /// <summary>Required distinct starts and exact primitive supply in each consecutive pool.</summary>
    public IReadOnlyList<(SpinOrbitPool Pool, int Required, LaurentPolynomial Available)> Capacities { get; }
    /// <summary>Product of the binomial counts for increasing starts in the free pools.</summary>
    public LaurentPolynomial Multiplicity { get; }

    internal SpinOrbitFamily(SpinOrbitCatalog catalog, string prefix, int index, int oppositeSize,
        SpinOrbitCoordinate[] coordinates)
    {
        (Catalog, OppositeSize, Coordinates) = (catalog, oppositeSize, Array.AsReadOnly(coordinates));
        Label = string.Join(' ', coordinates.Select(c => c.Label));
        var marks = catalog.IsVector ? string.Concat(coordinates.Select(c => c.Pool.QuadraticSign == 1 ? '+' : '-')) : "";
        Id = prefix + FormattableString.Invariant($"{index}/i{oppositeSize}{marks}:{Uri.EscapeDataString(Label)}");
        SideComparison = coordinates.Select(c => c.Comparison).FirstOrDefault(c => c != 0);
        NegationReversals = oppositeSize + coordinates.Where(c => c.Pool is { Exchanged: true, Sign: -1 })
            .Sum(c => 2 * c.Pool.Degree * c.First.Sum());
        (Capacities, Multiplicity) = SpinOrbitCounts.Count(catalog, coordinates);
    }

    /// <summary>Counts tuples at a prime power on this branch, with zero for insufficient supply.</summary>
    public BigInteger Count(BigInteger fieldSize)
    {
        Catalog.CheckField(fieldSize, native: false);
        return FamilyCount.Evaluate(fieldSize, Multiplicity, Capacities.Select(c => (c.Required, c.Available)));
    }

    /// <summary>Checks one ordered tuple directly, without visiting smaller residues.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³ − 1.</param>
    /// <param name="residues">Canonical residues in coordinate order, increasing within each refined pool.</param>
    public SpinOrbitRepresentative Representative(BigInteger fieldSize, IReadOnlyList<BigInteger> residues) =>
        new SpinOrbitStarts(this, fieldSize).Check(residues);

    /// <summary>Enumerates canonical tuples in increasing residue order within each pool.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³ − 1.</param>
    public IEnumerable<SpinOrbitRepresentative> Representatives(BigInteger fieldSize) =>
        new SpinOrbitStarts(this, fieldSize).Enumerate();
}
