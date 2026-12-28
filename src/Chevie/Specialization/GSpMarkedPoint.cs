using System.Numerics;

namespace Chevie;

// Owned by GSpValueDomain.Marked after field, chart and full-orbit validation.
// Public representatives retain this same immutable snapshot for replay.
internal sealed class GSpMarkedPoint
{
    private readonly GSpCharacterFamily character;
    private readonly GSpJordanClass label;
    internal BigInteger FieldSize { get; }
    internal IReadOnlyDictionary<string, Rational> Values { get; }
    internal IReadOnlyList<BigInteger> Digits { get; }

    internal GSpMarkedPoint(GSpCharacterFamily character, GSpJordanClass label, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> values, BigInteger[] digits)
    {
        (this.character, this.label, FieldSize, Values) = (character, label, fieldSize, values);
        Digits = Array.AsReadOnly(digits);
    }

    // A reopened selector can own equivalent immutable metadata objects.
    // The native ID fixes the dual scope; the class key and chart fix the lift.
    internal void RequireScope(GSpCharacterFamily row, GSpJordanClass column)
    {
        if (character.Id != row.Id || label.TypeName != column.TypeName ||
            label.Catalog.Multiplier.Name != column.Catalog.Multiplier.Name ||
            label.Catalog.Multiplier.Constant != column.Catalog.Multiplier.Constant ||
            label.Catalog.SquareRootName != column.Catalog.SquareRootName)
            throw new ArgumentException("The validated marks belong to another character or class chart.");
    }
}
