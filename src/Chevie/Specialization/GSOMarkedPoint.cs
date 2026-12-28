using System.Numerics;

namespace Chevie;

// Owned snapshot after the existing independent character and class validators agree.
internal sealed class GSOMarkedPoint
{
    private readonly GSOCharacterFamily character;
    private readonly GSOJordanClass label;
    internal BigInteger FieldSize { get; }
    internal IReadOnlyDictionary<string, Rational> Values { get; }
    internal IReadOnlyList<BigInteger> Digits { get; }

    private GSOMarkedPoint(GSOCharacterFamily character, GSOJordanClass label, GSOCharacterRepresentative row,
        IReadOnlyDictionary<string, Rational> values) =>
        (this.character, this.label, FieldSize, Values, Digits) = (character, label, row.FieldSize, values, row.Exponents);

    internal static GSOMarkedPoint Create(GSOCharacterCatalog catalog, GSOCharacterFamily character, GSOJordanClass label,
        BigInteger q, IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits) =>
        new(character, label, catalog.Representative(character.Id, q, digits), GSOClassDomain.Marked(label, q, values));

    internal void RequireScope(GSOCharacterFamily row, GSOJordanClass column)
    {
        if (character.Id != row.Id || label.TypeName != column.TypeName ||
            label.Catalog.Dimension != column.Catalog.Dimension || label.Catalog.WittSign != column.Catalog.WittSign ||
            label.Catalog.QMod4 != column.Catalog.QMod4 || label.Catalog.MultiplierSquareClass != column.Catalog.MultiplierSquareClass)
            throw new ArgumentException("The validated marks belong to another GSO character or class frame.");
    }
}
