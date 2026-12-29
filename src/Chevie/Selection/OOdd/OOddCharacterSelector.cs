using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens O(2n+1,q) at odd q, with both determinant components and both central characters.</summary>
    /// <param name="rank">Positive rank n.</param><param name="qMod4">Required residue 1 or 3.</param>
    public static OOddCharacterSelector OOdd(int rank, int qMod4 = 1) => new(rank, qMod4, OddOrthogonalIsometryKind.Full);

    /// <summary>Opens the finite quotient O(2n+1,q)/{±I} at odd q, represented by determinant-one isometries.</summary>
    /// <param name="rank">Positive rank n.</param><param name="qMod4">Required residue 1 or 3.</param>
    public static OOddCharacterSelector POImageOdd(int rank, int qMod4 = 1) => new(rank, qMod4, OddOrthogonalIsometryKind.ProjectiveImage);

    /// <summary>Opens the finite projective image of SO(2n+1,q) at odd q. Its scalar kernel is trivial.</summary>
    /// <param name="rank">Positive rank n.</param><param name="qMod4">Required residue 1 or 3.</param>
    public static OOddCharacterSelector PSOImageOdd(int rank, int qMod4 = 1) => new(rank, qMod4, OddOrthogonalIsometryKind.ProperProjectiveImage);
}

// TsChevie selection/orthogonal/OddDimension.ts (MIT, see PROVENANCE.md).
/// <summary>Lazy odd-dimensional isometry families and ordinary values at odd q.</summary>
/// <remarks>Write g = c h with c = det(g) and h in SO. Full O has two lifts of each h,
/// ordered +1 then −1. The two finite images use h alone with distinct selector identities.</remarks>
public sealed partial class OOddCharacterSelector
{
    private readonly ReciprocalFamilySelector so;
    private readonly FamilyStream<OOddCharacterFamily> rows;
    private readonly FamilyStream<OOddClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    private bool Full => Kind == OddOrthogonalIsometryKind.Full;

    /// <summary>Full isometries or the chosen finite image.</summary>
    public OddOrthogonalIsometryKind Kind { get; }
    /// <summary>Lie rank of the SO factor.</summary>
    public int Rank => so.Rank;
    /// <summary>Vector dimension 2n+1.</summary>
    public int Dimension { get; }
    /// <summary>Required residue of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Order of SO times the number of scalar components in this target.</summary>
    public LaurentPolynomial GroupOrder => Full ? 2 * so.GroupOrder : so.GroupOrder;

    internal OOddCharacterSelector(int rank, int qMod4, OddOrthogonalIsometryKind kind)
    {
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        so = OrdinaryCharacterSelector.SOOdd(rank);
        (Kind, Dimension, QMod4) = (kind, checked(2 * rank + 1), qMod4);
        var series = kind switch
        {
            OddOrthogonalIsometryKind.Full => "O",
            OddOrthogonalIsometryKind.ProjectiveImage => "PO-image",
            OddOrthogonalIsometryKind.ProperProjectiveImage => "PSO-image",
            _ => throw new ArgumentOutOfRangeException(nameof(kind))
        };
        var identity = FamilyIdentity.OddOrthogonal(series, Dimension, 1, QMod4);
        rowPrefix = identity.Prefix("character");
        columnPrefix = identity.Prefix("class");
        rows = new(Mark(so.Families.Select(r => new OddOrthogonalRow(rank, r)),
            (i, r, s) => new OOddCharacterFamily(identity, i, r, s)));
        columns = new(Mark(so.ClassFamilies, (i, c, s) => new OOddClassFamily(identity, i, c, s)));
    }

    private IEnumerable<TFamily> Mark<TSource, TFamily>(IEnumerable<TSource> source, Func<int, TSource, int?, TFamily> create)
    {
        var index = 0;
        foreach (var family in source)
        {
            yield return create(index++, family, Full ? 1 : null);
            if (Full) yield return create(index++, family, -1);
        }
    }

    internal static string Label(string label, int? sign) =>
        sign.HasValue ? label + (sign == 1 ? " scalar 1" : " scalar -1") : label;

    /// <summary>Pages ordinary families from a zero-based offset with a positive page size.</summary>
    public OrdinaryPage<OOddCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Page(offset, limit, static r => r);
    /// <summary>Pages class families from a zero-based offset with a positive page size.</summary>
    public OrdinaryPage<OOddClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit, static c => c);
    /// <summary>Replays a character ID for this target, rank and residue.</summary>
    public OOddCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Replays a class ID for this target, rank and residue.</summary>
    public OOddClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Checks the residue and odd characteristic of a supplied prime power.</summary>
    public bool Admits(BigInteger fieldSize) => SelectorFields.AdmitsOddResidue(fieldSize, QMod4);

    /// <summary>Counts the members of a character or class family with its sign fixed.</summary>
    /// <param name="id">Native row or column ID.</param><param name="fieldSize">Odd prime power in this residue branch.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        ReciprocalFamily family = id.StartsWith(rowPrefix, StringComparison.Ordinal) ? Character(id).Orthogonal : Class(id).Orthogonal;
        return family.Count(fieldSize);
    }

    /// <summary>Counts irreducibles over a compatible odd prime power, including both central characters in O.</summary>
    public BigInteger CharacterCount(BigInteger fieldSize) => Count(so.Families, fieldSize);
    /// <summary>Counts classes over a compatible odd prime power, including both determinant components in O.</summary>
    public BigInteger ClassCount(BigInteger fieldSize) => Count(so.ClassFamilies, fieldSize);

    private BigInteger Count(IEnumerable<ReciprocalFamily> families, BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        var count = families.Aggregate(BigInteger.Zero, (sum, f) => sum + f.Count(fieldSize));
        return Full ? 2 * count : count;
    }
}
