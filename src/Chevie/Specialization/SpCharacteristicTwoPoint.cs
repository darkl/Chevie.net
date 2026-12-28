using System.Numerics;

namespace Chevie;

// One owned ordinal snapshot after both characteristic-two orbit domains pass.
internal sealed record SpCharacteristicTwoPoint(string CharacterId, string ClassName, BigInteger FieldSize,
    IReadOnlyDictionary<string, Rational> Values, IReadOnlyList<Rational> Phases, IReadOnlyList<BigInteger> Digits)
{
    internal static SpCharacteristicTwoPoint Create(SpCharacteristicTwoCharacterFamily row,
        SpCharacteristicTwoJordanClass label, BigInteger q, IReadOnlyDictionary<string, Rational> values,
        IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.CharacteristicTwo(q);
        ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        if (digits.Length != row.Orbits.Count)
            throw new ArgumentException("Supply one start per determinant coordinate.", nameof(exponents));
        row.ValidateOrbits(q, row.Orbits.Select((o, i) =>
            new Rational(digits[i], BigInteger.Pow(q, o.Degree) - o.Sign)).ToArray());
        var (copy, phases) = SelectorPhases.Snapshot(values, label.Primary.Count, i => label.Primary[i].Orbit);
        label.ValidateOrbits(q, phases);
        return new(row.Id, label.TypeName, q, copy, Array.AsReadOnly(phases), Array.AsReadOnly(digits));
    }
}
