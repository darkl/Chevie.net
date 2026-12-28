using System.Numerics;

namespace Chevie;

// An owned original chart after both class and character domains pass.
internal sealed record GSpCharacteristicTwoPoint(string CharacterId, string ClassName, string? MultiplierName,
    int? Constant, BigInteger FieldSize, IReadOnlyDictionary<string, Rational> Values, IReadOnlyList<BigInteger> Digits)
{
    internal static GSpCharacteristicTwoPoint Create(GSpCharacteristicTwoCharacterFamily row,
        GSpCharacteristicTwoJordanClass label, BigInteger q, IReadOnlyDictionary<string, Rational> values,
        IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        if (digits.Length != row.Inputs.Count)
            throw new ArgumentException("Supply every determinant start followed by omega.", nameof(exponents));
        var (copy, _) = label.Snapshot(q, values);
        row.Isometry.ValidateOrbits(q, row.Orbits.Select((o, i) =>
            new Rational(digits[i], BigInteger.Pow(q, o.Degree) - o.Sign)).ToArray());
        return new(row.Id, label.TypeName, label.Catalog.Multiplier.Name, label.Catalog.Multiplier.Constant,
            q, copy, Array.AsReadOnly(digits));
    }

    internal void RequireScope(GSpCharacteristicTwoCharacterFamily row, GSpCharacteristicTwoJordanClass label)
    {
        if (CharacterId != row.Id || ClassName != label.TypeName || MultiplierName != label.Catalog.Multiplier.Name ||
            Constant != label.Catalog.Multiplier.Constant)
            throw new ArgumentException("The validated marks belong to another character or class chart.");
    }
}
