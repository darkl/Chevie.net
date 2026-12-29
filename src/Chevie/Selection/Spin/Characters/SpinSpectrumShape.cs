namespace Chevie;

/// <summary>Source of a normalized Spin character parameter.</summary>
public enum SpinCharacterKind
{
    /// <summary>A vector row pulled back along the covering map.</summary>
    Vector,
    /// <summary>An ordinary row with nontrivial covering sign.</summary>
    Faithful,
    /// <summary>An ordered packet fixed by the residual norm twist, of either covering sign.</summary>
    Paired
}

/// <summary>Affine exponent slope(q) k[coordinate] + offset(q) on an ordinary GL or U factor.</summary>
/// <param name="Coordinate">Zero-based orbit position, or null for the constant exceptional slot.</param>
/// <param name="Slope">Coefficient of the marked residue.</param>
/// <param name="Offset">Rational polynomial, integral on this field branch.</param>
public readonly record struct SpinCharacterWeight(int? Coordinate, LaurentPolynomial Slope, LaurentPolynomial Offset);

// Selector.ts and ExchangeSpectrum.ts (MIT, PROVENANCE.md). Both end
// frames share this Levi product. Only the volume and row marks change.
internal sealed class SpinSpectrumShape
{
    internal SpinCharacterCatalog Catalog { get; }
    internal SpinFixedSymbol First { get; }
    internal SpinFixedSymbol? Second { get; }
    internal SpinCharacterKind Kind { get; }
    internal bool Disconnected { get; }
    internal SpinOrbitFamily Orbits { get; }
    internal IReadOnlyList<int> Exceptional { get; }
    internal int OppositeSign { get; }
    internal IReadOnlyList<SpinCharacterMark> Members { get; }
    internal IReadOnlyList<string> BlockCharacters { get; }
    internal IReadOnlyList<SpCharacterFactor> Factors { get; }
    internal IReadOnlyList<SpinCharacterWeight> Weights { get; }
    internal Lazy<LaurentPolynomial> Degree { get; }

    internal SpinSpectrumShape(SpinCharacterCatalog catalog, SpinFixedSymbol first, SpinFixedSymbol? second,
        bool paired, bool disconnected, SpinOrbitFamily orbits, int oppositeSign, int[] exceptional)
    {
        (Catalog, First, Second, Disconnected, Orbits, OppositeSign) =
            (catalog, first, second, disconnected, orbits, oppositeSign);
        Exceptional = Array.AsReadOnly(exceptional);
        var even = catalog.Dimension % 2 == 0;
        var quadratic = second == null;
        Kind = paired ? SpinCharacterKind.Paired : quadratic ? SpinCharacterKind.Faithful : SpinCharacterKind.Vector;
        var count = paired ? (even && first.Rank > 0 && (!quadratic || disconnected) ? 4 : 2)
            : disconnected ? 2 : 1;
        Members = Array.AsReadOnly(Enumerable.Range(0, count)
            .Select(i => new SpinCharacterMark(Kind, disconnected, i)).ToArray());
        BlockCharacters = paired ? Array.AsReadOnly(orbits.Coordinates.Select((_, i) =>
            FormattableString.Invariant($"k{i}")).ToArray()) : [];
        (Factors, Weights) = Chart();
        Degree = new(() =>
        {
            var fixedFactors = new List<(LaurentPolynomial, LaurentPolynomial)>(2);
            if (first.Rank > 0) fixedFactors.Add(first.Factor(even, quadratic));
            if (second is { Rank: > 0 }) fixedFactors.Add(second.Factor(even, false));
            // The ordinary component and the norm-twist stabilizer divide independently.
            var divisor = (disconnected ? 2 : 1) * (paired ? 2 : 1);
            return JordanDegree.Compute(catalog.SpinOrder, fixedFactors, Factors, divisor);
        });
    }

    private (IReadOnlyList<SpCharacterFactor>, IReadOnlyList<SpinCharacterWeight>) Chart()
    {
        var q = LaurentPolynomial.Variable;
        var half = new Rational(1, 2);
        var cover = Orbits.Catalog.CoveringSign;
        var factors = new List<SpCharacterFactor>();
        var powers = new List<SpinCharacterWeight>();
        var free = 0;
        if (Exceptional.Count != 0)
        {
            factors.Add(new("x", 1, OppositeSign, Exceptional.ToArray()));
            powers.Add(new(null, LaurentPolynomial.Zero, (q - OppositeSign + 1 - cover) * new Rational(1, 4)));
        }
        for (var i = 0; i < Orbits.Coordinates.Count; i++)
        {
            var c = Orbits.Coordinates[i];
            var (d, s) = (c.Pool.Degree, c.Pool.Sign);
            if (c.Pool.Exchanged)
            {
                var field = q.Pow(d);
                var slope = field + s;
                var norm = cover == -1 ? (field - 1).DivideExact(q - 1) : LaurentPolynomial.Zero;
                Add(2 * d, 1, c.First, slope, (slope + (1 - s) * norm) * half);
            }
            else
            {
                Add(d, s, c.First, LaurentPolynomial.One, LaurentPolynomial.Zero);
                Add(d, s, c.Second, LaurentPolynomial.One, c.Modulus * half);
            }

            void Add(int degree, int sign, IReadOnlyList<int> parts, LaurentPolynomial slope, LaurentPolynomial offset)
            {
                if (parts.Count == 0) return;
                factors.Add(new(FormattableString.Invariant($"f{free++}"), degree, sign, parts.ToArray()));
                powers.Add(new(i, slope, offset));
            }
        }
        return (factors.AsReadOnly(), Kind == SpinCharacterKind.Paired ? [] : powers.AsReadOnly());
    }
}
