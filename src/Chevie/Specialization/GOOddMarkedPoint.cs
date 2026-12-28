using System.Numerics;

namespace Chevie;

// One owned exact chart for h and c, after both independent domains pass.
internal sealed record GOOddMarkedPoint(string CharacterId, string ClassName, int Residue, BigInteger FieldSize,
    IReadOnlyDictionary<string, Rational> Values, IReadOnlyList<Rational> Phases, IReadOnlyList<BigInteger> Digits)
{
    internal static GOOddMarkedPoint Create(GOOddCharacterFamily row, GOOddJordanClass label, int residue, BigInteger q,
        IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(q, residue); ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        if (digits.Length != row.Inputs.Count) throw new ArgumentException("Supply all SO starts followed by the scalar exponent.", nameof(exponents));
        var (copy, phases) = SelectorPhases.Snapshot(values, label.Inputs.Count, i => label.Inputs[i].Name);
        if (!(phases[^1] * (q - 1)).IsInteger)
            throw new ArgumentException("The actual scalar c must belong to the base-field multiplicative group.", nameof(values));
        SpCharacterDomain.ValidateOrbits(label.OrthogonalClass.Primary, row.Orbits.Select(o => (o.Degree, o.Sign)).ToArray(),
            q, phases[..^1], digits[..^1]);
        return new(row.Id, label.TypeName, residue, q, copy, Array.AsReadOnly(phases), Array.AsReadOnly(digits));
    }
    internal void RequireScope(GOOddCharacterFamily row, GOOddJordanClass label, int residue)
    {
        if (CharacterId != row.Id || ClassName != label.TypeName || Residue != residue)
            throw new ArgumentException("The validated marks belong to another character, class or residue chart.");
    }
}
