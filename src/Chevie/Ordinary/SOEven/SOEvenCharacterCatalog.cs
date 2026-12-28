using System.Globalization;
using System.Numerics;

namespace Chevie;

/// <summary>Ordered ordinary dual symbols and Fourier/Jordan expansions for proper even SO at odd q.</summary>
/// <remarks>The catalog is independent of field residue. Expression localizes a selected row
/// on a supplied marked class and retains exact spinor and residue phases.</remarks>
public sealed class SOEvenCharacterCatalog
{
    private readonly FamilyStream<SOEvenCharacterFamily> rows;
    private readonly string prefix;
    private readonly FamilyIdentity? identity;
    private readonly int maximumTerms;
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Even defining dimension, at least four.</summary>
    public int Dimension { get; }
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Order of the rational SO vector group in q.</summary>
    public LaurentPolynomial GroupOrder => order.Value;

    /// <summary>Opens a lazy proper-SO dual catalog in the canonical vector frame.</summary>
    /// <param name="dimension">Even dimension 2n, at least four.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="maximumTerms">Positive bound on each requested Fourier/Jordan expansion.</param>
    public SOEvenCharacterCatalog(int dimension, int wittSign = 1, int maximumTerms = 100_000)
        : this(dimension, wittSign, maximumTerms, null) { }

    internal SOEvenCharacterCatalog(int dimension, int wittSign, int maximumTerms, FamilyIdentity? identity)
    {
        SOEvenJordanClass.ValidateGroup(dimension, wittSign);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        (Dimension, WittSign) = (dimension, wittSign);
        this.maximumTerms = maximumTerms;
        this.identity = identity;
        prefix = identity?.Prefix("character") ?? FormattableString.Invariant($"ordinary-so-even/v1/{dimension}/{wittSign}/character/");
        order = new(() => OrthogonalBlockChoice.FactorOrder(dimension / 2, wittSign));
        rows = new(Enumerate(maximumTerms));
    }

    /// <summary>Lists dual families at a zero-based offset with positive page size.</summary>
    /// <remarks>Opaque IDs are stable across field sizes and scoped to this dimension, form and catalog.</remarks>
    public OrdinaryPage<SOEvenCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static r => r);

    /// <summary>Counts the members of a family at an arbitrary-precision odd prime power.</summary>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        var row = rows.Lookup(id, prefix, static r => r.Id);
        ReciprocalFamilySelector.ValidateField(fieldSize);
        return FamilyCount.Evaluate(fieldSize, row.Multiplicity, row.Capacities.Select(c => (c.Required, c.Available)));
    }

    /// <summary>Checks full, disjoint free dual orbits at supplied integer exponents.</summary>
    /// <param name="id">A character ID in this catalog.</param>
    /// <param name="fieldSize">Odd prime power of arbitrary size, with characteristic at most 2^53 − 1.</param>
    /// <param name="exponents">One integer per free dual orbit in input order.</param>
    public void ValidateParameters(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        var row = rows.Lookup(id, prefix, static r => r.Id);
        SpCharacterDomain.ValidateOrbits([], row.Orbits.Select(o => (o.Degree, o.Sign)).ToArray(), fieldSize, [], exponents);
    }

    /// <summary>Evaluates one catalog row symbolically on a supplied intrinsically marked SO class.</summary>
    /// <param name="id">A replayable character ID in this dimension and Witt form.</param>
    /// <param name="label">The class with its connected labels and determinant orientation.</param>
    /// <param name="maximumTerms">Optional localized term budget, defaulting to the catalog budget.</param>
    /// <returns>An exact expression with determinant, spinor and residue phases.</returns>
    public SOEvenCharacterExpression Expression(string id, SOEvenJordanClass label, int? maximumTerms = null) =>
        new(label, rows.Lookup(id, prefix, static r => r.Id), maximumTerms ?? this.maximumTerms);

    internal SOEvenCharacterFamily Row(string id) => rows.Lookup(id, prefix, static r => r.Id);
    internal IEnumerable<SOEvenCharacterFamily> Families => rows.Replay();

    private IEnumerable<SOEvenCharacterFamily> Enumerate(int maximumTerms)
    {
        var cache = new Dictionary<int, SOEvenFixedCharacter?[]> { [0] = [null] };
        var index = 0;
        for (var fixedRank = 0; fixedRank <= Dimension / 2; fixedRank++)
        foreach (var profile in ReciprocalProfile.Enumerate(Dimension / 2 - fixedRank, 'k'))
        for (var b = 0; b <= fixedRank; b++)
        foreach (var positive in Fixed(fixedRank - b))
        foreach (var negative in Fixed(b))
        {
            if (ReciprocalSupply.ProfileWittSign(profile.Primary, (positive?.WittSign ?? 1) * (negative?.WittSign ?? 1)) != WittSign) continue;
            var pair = positive != null && negative != null && !positive.IsDegenerate && !negative.IsDegenerate;
            var fork = (positive?.IsDegenerate ?? true) && (negative?.IsDegenerate ?? true);
            foreach (var orientation in fork ? new SOOrientation?[] { SOOrientation.Even, SOOrientation.Odd } : [null])
            foreach (var constituent in pair ? new int?[] { 0, 1 } : [null])
            {
                var label = (positive?.Symbol.Label ?? "( | )") + " −1 " + (negative?.Symbol.Label ?? "( | )");
                if (profile.Shape.Length != 0) label += " " + profile.Shape;
                var primaryLength = label.Length;
                if (orientation != null) label += " frame " + orientation.ToString()!.ToLowerInvariant();
                if (constituent != null) label += " constituent " + (constituent == 0 ? "+" : "-");
                var id = identity?.Id("character", index, label) ??
                    prefix + index.ToString(CultureInfo.InvariantCulture) + "/" + Uri.EscapeDataString(label);
                index++;
                yield return new(Dimension, WittSign, id, label, primaryLength, profile, positive, negative,
                    orientation, constituent, maximumTerms);
            }
        }

        SOEvenFixedCharacter?[] Fixed(int rank)
        {
            if (!cache.TryGetValue(rank, out var found)) cache[rank] = found = SOEvenFixedCharacter.Canonical(rank).ToArray();
            return found;
        }
    }
}
