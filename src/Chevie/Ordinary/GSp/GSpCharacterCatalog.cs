using System.Numerics;
using System.Globalization;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens ordinary GSp(2n, q) character and class families on one odd-field residue branch.</summary>
    /// <param name="rank">Positive semisimple rank n.</param>
    /// <param name="qMod4">Required odd residue, one or three.</param>
    /// <remarks>Both sides retain branch-scoped native IDs. Complete expressions, term pages
    /// and exact specializations share the supplied-class evaluation engine.</remarks>
    public static GSpCharacterCatalog GSp(int rank, int qMod4 = 1)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        return new(checked(2 * rank), qMod4);
    }
}

// selection/symplectic/Characters.ts and DualCharacterDomain.ts (MIT, PROVENANCE.md).
/// <summary>Lazy ordinary GSp character and class families with replayable exact values.</summary>
/// <remarks>Native IDs include the odd residue branch. Zero-multiplicity small-field families
/// remain in the stream, preserving replay and page order. Counts need no cyclotomic realization.</remarks>
public sealed partial class GSpCharacterCatalog
{
    private readonly FamilyStream<GSpCharacterFamily> rows;
    private readonly FamilyIdentity identity;
    private readonly string prefix;
    private readonly Lazy<LaurentPolynomial> groupOrder;
    /// <summary>Even vector dimension, at least two.</summary>
    public int Dimension { get; }
    /// <summary>Semisimple rank n.</summary>
    public int Rank => Dimension / 2;
    /// <summary>Required field residue, one or three modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Order (q−1)|Sp(2n,q)| of the full rational similitude group.</summary>
    public LaurentPolynomial GroupOrder => groupOrder.Value;

    /// <summary>Creates a symbolic catalog without choosing q or constructing class values.</summary>
    /// <param name="dimension">Even defining dimension 2n.</param>
    /// <param name="qMod4">Required odd residue, one or three.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension or residue is invalid.</exception>
    public GSpCharacterCatalog(int dimension, int qMod4 = 1)
    {
        if (dimension < 2 || dimension % 2 != 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        (Dimension, QMod4) = (dimension, qMod4);
        identity = new(new Dictionary<string, object> {
            ["kind"] = "gsp", ["rank"] = Rank, ["characteristic"] = 0, ["qMod4"] = qMod4
        }, "gsp");
        prefix = identity.Prefix("character");
        groupOrder = new(() => (LaurentPolynomial.Variable - 1) * SpJordanClass.GroupOrder(Rank));
        rows = new(Enumerate());
        columnPrefix = identity.Prefix("class");
        columns = new(EnumerateClasses());
    }

    /// <summary>Pages native-order character families, with one family per Clifford orbit.</summary>
    /// <param name="offset">Zero-based offset or the previous page's NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    public OrdinaryPage<GSpCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static row => row);

    /// <summary>Replays an exact native character ID within this group and field branch.</summary>
    /// <param name="id">An exact character ID from Characters in the same rank and residue.</param>
    /// <exception cref="ArgumentException">The ID belongs to another scope or is malformed.</exception>
    public GSpCharacterFamily Character(string id) => rows.Lookup(id, prefix, static row => row.Id);

    /// <summary>Tests the odd residue of a prime-power field, without any cyclotomic bound.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The size is not a prime power.</exception>
    public bool Admits(BigInteger fieldSize) => SelectorFields.AdmitsOddResidue(fieldSize, QMod4);

    /// <summary>Counts members of a character or class family at an arbitrary-precision field size.</summary>
    /// <param name="id">A character or class ID in this catalog.</param>
    /// <param name="fieldSize">An odd prime power on this residue branch, of arbitrary size.</param>
    /// <returns>Zero when distinct free reciprocal orbits are unavailable.</returns>
    /// <exception cref="ArgumentException">The ID or field branch is incompatible.</exception>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        if (id.StartsWith(columnPrefix, StringComparison.Ordinal))
        {
            var column = Class(id);
            SelectorFields.OddResidue(fieldSize, QMod4);
            return FamilyCount.Evaluate(fieldSize, column.Multiplicity,
                column.Capacities.Select(c => (c.Required, c.Available)));
        }
        var row = Character(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        return Count(row, fieldSize);
    }

    /// <summary>Counts all ordinary irreducibles on this field branch, without enumerating their marks.</summary>
    /// <param name="fieldSize">An arbitrary-precision odd prime power satisfying QMod4.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, row) => sum + Count(row, fieldSize));
    }

    /// <summary>Opens the existing class-side catalog at one fixed multiplier in this dimension.</summary>
    /// <remarks>The returned class catalog records its multiplier square class and is independent
    /// of this character catalog's residue; validate both domains before comparing selected marks.</remarks>
    /// <param name="multiplierSquareClass">Square or nonsquare branch at one fixed multiplier.</param>
    /// <param name="multiplier">A formal nonzero base-field multiplier by default, or ±1.</param>
    public GSpClassCatalog ClassCatalog(MultiplierSquareClass multiplierSquareClass = MultiplierSquareClass.Square,
        GSpMultiplier? multiplier = null) => new(Dimension, multiplierSquareClass, multiplier);

    /// <summary>Validates full disjoint reciprocal exponents followed by one omega exponent.</summary>
    /// <param name="id">A character ID from this catalog.</param>
    /// <param name="fieldSize">Odd prime power on the selected residue branch.</param>
    /// <param name="exponents">Unreduced integer marks in Inputs order, including omega last.</param>
    /// <remarks>Free degree-one trivial and quadratic marks belong to fixed-symbol series.
    /// The omega mark is unrestricted and has the displayed stabilizer quotient modulus.</remarks>
    /// <exception cref="ArgumentException">A count, signed return, period or disjointness condition fails.</exception>
    public void ValidateParameters(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        var row = Character(id);
        ArgumentNullException.ThrowIfNull(exponents);
        SelectorFields.OddResidue(fieldSize, QMod4);
        if (exponents.Count != row.Inputs.Count)
            throw new ArgumentException("Supply each free exponent and the multiplier exponent.", nameof(exponents));
        var points = new HashSet<Rational>();
        for (var i = 0; i < row.Orbits.Count; i++)
        {
            var orbit = row.Orbits[i];
            SpCharacterDomain.CheckOrbit(points, fieldSize,
                new Rational(exponents[i], BigInteger.Pow(fieldSize, orbit.Degree) - orbit.Sign),
                orbit.Degree, orbit.Sign, nameof(exponents));
        }
    }

    /// <summary>Localizes one ordinary family on a supplied rational GSp Jordan profile.</summary>
    /// <param name="id">Exact native character ID on this residue branch.</param>
    /// <param name="label">A class in the same dimension, with its multiplier and rational marks.</param>
    /// <param name="maximumTerms">Positive budget for the complete Fourier/cycle expansion and collected terms.</param>
    /// <returns>Complete exact terms and checked cyclotomic specialization at supplied marks.</returns>
    /// <exception cref="ArgumentException">The character ID or class dimension belongs to another scope.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The expansion budget is not positive.</exception>
    /// <exception cref="InvalidOperationException">The complete expansion exceeds the budget.</exception>
    public GSpCharacterExpression Expression(string id, GSpJordanClass label, int maximumTerms = 100_000) =>
        new(this, Character(id), label, maximumTerms);

    private static BigInteger Count(GSpCharacterFamily row, BigInteger q) =>
        FamilyCount.Evaluate(q, row.Multiplicity, row.Capacities.Select(c => (c.Required, c.Available)));

    private IEnumerable<GSpCharacterFamily> Enumerate()
    {
        var index = 0;
        foreach (var row in ReciprocalSymbols.Profiles(Rank, symplectic: true, restoreNegativeOrder: false))
        {
            var label = Description(row);
            yield return new(Dimension, identity.Id("character", index++, label), label, row);
        }
    }

    private static string Description(ReciprocalRow row)
    {
        var parts = new List<string> { Symbol(row.Positive) };
        if (row.Negative != null) parts.Add("−1 " + Symbol(row.Negative));
        foreach (var p in row.Profile.Primary)
            parts.Add(FormattableString.Invariant($"{(p.Sign == 1 ? "+" : "−")}{p.Degree}[{Numbers(p.Partition)}]"));
        return string.Join(' ', parts);

        static string Numbers(IEnumerable<int> values) =>
            string.Join(',', values.Select(x => x.ToString(CultureInfo.InvariantCulture)));
        static string Symbol(ReciprocalSymbol symbol) =>
            "(" + Numbers(symbol.Upper) + " | " + Numbers(symbol.Lower) + ")";
    }
}
