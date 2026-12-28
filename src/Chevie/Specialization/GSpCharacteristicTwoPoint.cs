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
        return FromOwnedDigits(row, label, q, values, digits);
    }

    // Quotient inputs omit omega. Construct the owned center-trivial extension
    // once rather than copying through successive free/full-coordinate arrays.
    internal static GSpCharacteristicTwoPoint CenterTrivial(GSpCharacteristicTwoCharacterFamily row,
        GSpCharacteristicTwoJordanClass label, BigInteger q, IReadOnlyDictionary<string, Rational> values,
        IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        if (exponents.Count != row.Inputs.Count - 1)
            throw new ArgumentException("Supply only the free determinant starts; omega is fixed to zero.", nameof(exponents));
        var digits = new BigInteger[row.Inputs.Count];
        for (var i = 0; i < exponents.Count; i++) digits[i] = exponents[i];
        return FromOwnedDigits(row, label, q, values, digits);
    }

    private static GSpCharacteristicTwoPoint FromOwnedDigits(GSpCharacteristicTwoCharacterFamily row,
        GSpCharacteristicTwoJordanClass label, BigInteger q, IReadOnlyDictionary<string, Rational> values, BigInteger[] digits)
    {
        var copy = label.Snapshot(q, values);
        row.Isometry.ValidateDeterminants(q, digits);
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
