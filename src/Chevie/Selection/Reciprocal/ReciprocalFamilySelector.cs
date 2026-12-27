using System.Globalization;
using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens the ordinary character and class catalog of Sp(2n, q) for odd q.</summary>
    /// <param name="rank">Positive rank n.</param>
    /// <param name="maximumTerms">Positive expansion budget for one selected symbolic value.</param>
    public static SpCharacterSelector Sp(int rank, int maximumTerms = 100_000) => new(rank, maximumTerms);

    /// <summary>Opens the character and class families of SO(2n + 1, q) for odd q.</summary>
    /// <param name="rank">Positive rank n.</param>
    public static ReciprocalFamilySelector SOOdd(int rank) => new(rank, symplectic: false);
}

// TsChevie selection/Reciprocal.ts and Selection.ts (MIT, see PROVENANCE.md).
/// <summary>Symbolic family streams for Sp(2n) and SO(2n + 1) in odd characteristic.</summary>
/// <remarks>Pages retain families of zero multiplicity at small fields to keep identifiers independent of q.</remarks>
public partial class ReciprocalFamilySelector
{
    private readonly string rowPrefix;
    private readonly string columnPrefix;
    private readonly FamilyStream<ReciprocalCharacterFamily> rows;
    private readonly FamilyStream<ReciprocalClassFamily> columns;
    private readonly Lazy<LaurentPolynomial> groupOrder;

    internal ReciprocalFamilySelector(int rank, bool symplectic)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        Rank = rank;
        groupOrder = new(() => SpJordanClass.GroupOrder(rank));
        var kind = symplectic ? "sp" : "so-odd";
        var characteristic = symplectic ? "\"characteristic\":0," : "";
        var group = FormattableString.Invariant($"{{{characteristic}\"kind\":\"{kind}\",\"rank\":{rank}}}");
        var key = "ordinary/v1/" + Uri.EscapeDataString(group);
        rowPrefix = key + "/character/";
        columnPrefix = key + "/class/";
        rows = new(ReciprocalSymbols.Rows(rank, symplectic, (i, label) => rowPrefix + Suffix(i, label)));
        columns = new(ReciprocalBlocks.Columns(rank, symplectic, (i, label) => columnPrefix + Suffix(i, label)));

        // encodeURIComponent leaves parentheses in the native symbol and class labels.
        string Suffix(int index, string label) => index.ToString(CultureInfo.InvariantCulture) + "/" +
            Uri.EscapeDataString($"[\"{kind}\",\"{label}\"]").Replace("%28", "(").Replace("%29", ")");
    }

    /// <summary>Lie rank n of the selected group.</summary>
    public int Rank { get; }
    /// <summary>Order of the finite group as a polynomial in q.</summary>
    public LaurentPolynomial GroupOrder => groupOrder.Value;

    /// <summary>Lists dual families from a zero-based offset with a positive page size.</summary>
    public OrdinaryPage<ReciprocalCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static row => row);

    /// <summary>Lists rational class families from a zero-based offset with a positive page size.</summary>
    public OrdinaryPage<ReciprocalClassFamily> Classes(int offset = 0, int limit = 32) =>
        columns.Page(offset, limit, static column => column);

    internal ReciprocalCharacterFamily Row(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    internal ReciprocalClassFamily Column(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);

    /// <summary>Counts members of a row or column family, returning zero for insufficient orbit supply.</summary>
    /// <param name="id">An identifier from this selector.</param>
    /// <param name="fieldSize">An odd prime power of arbitrary precision.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        ReciprocalFamily family = id.StartsWith(rowPrefix, StringComparison.Ordinal) ? Row(id) : Column(id);
        ValidateField(fieldSize);
        return FamilyCount.Evaluate(fieldSize, family.Multiplicity,
            family.Capacities.Select(c => (c.Required, c.Available)));
    }

    internal static void ValidateField(BigInteger fieldSize)
    {
        if (PrimePower.Validate(fieldSize).Characteristic.IsEven)
            throw new ArgumentOutOfRangeException(nameof(fieldSize), "An odd prime power is required.");
    }
}
