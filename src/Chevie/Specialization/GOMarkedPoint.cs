using System.Numerics;

namespace Chevie;

// Owned snapshot after the existing independent character and class validators agree.
internal sealed class GOMarkedPoint
{
    private readonly GOCharacterFamily character;
    private readonly GOJordanClass label;
    internal BigInteger FieldSize { get; }
    internal IReadOnlyDictionary<string, Rational> Values { get; }
    internal IReadOnlyList<BigInteger> Digits { get; }

    private GOMarkedPoint(GOCharacterFamily character, GOJordanClass label, GOCharacterRepresentative row,
        IReadOnlyDictionary<string, Rational> values) =>
        (this.character, this.label, FieldSize, Values, Digits) = (character, label, row.FieldSize, values, row.Exponents);

    internal static GOMarkedPoint Create(GOCharacterCatalog catalog, GOCharacterFamily character, GOJordanClass label,
        BigInteger q, IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits) =>
        new(character, label, catalog.Representative(character.Id, q, digits), OrthogonalSimilitudeDomain.Marked(q, label.Catalog.QMod4,
            label.Catalog.MultiplierSquareClass, label.Inputs, label.Primary, label.SelfDualFixed, label.ScalarOrder, values));

    internal void RequireScope(GOCharacterFamily row, GOJordanClass column)
    {
        if (character.Id != row.Id || label.TypeName != column.TypeName ||
            label.Catalog.Dimension != column.Catalog.Dimension || label.Catalog.WittSign != column.Catalog.WittSign ||
            label.Catalog.QMod4 != column.Catalog.QMod4 || label.Catalog.MultiplierSquareClass != column.Catalog.MultiplierSquareClass)
            throw new ArgumentException("The validated marks belong to another GO character or class frame.");
    }
}
