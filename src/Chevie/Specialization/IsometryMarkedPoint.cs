using System.Numerics;

namespace Chevie;

// The reciprocal coordinates are the same on an isometry and on its SO
// source. Scalar signs, Clifford choices and quotient constraints stay on
// the selected families. Both direct evaluation and replay pair exactly
// the starts and turns checked here, even for a mutable caller-owned view.
internal readonly struct IsometryMarkedPoint
{
    private readonly IReadOnlyList<(string Orbit, SpPrimary Block)> primary;
    internal BigInteger FieldSize { get; }
    internal IReadOnlyDictionary<string, Rational> Eigenvalues { get; }
    internal IReadOnlyList<Rational> Phases { get; }
    internal IReadOnlyList<BigInteger> Exponents { get; }

    internal IsometryMarkedPoint(ReciprocalFamily row, IReadOnlyList<(string Orbit, SpPrimary Block)> primary,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        var (copy, phases) = SelectorPhases.Snapshot(eigenvalues, primary.Count, i => primary[i].Orbit);
        SpCharacterDomain.ValidateOrbits(primary, row.Orbits.Select(o => (o.Degree, o.Sign)).ToArray(),
            fieldSize, phases, digits);
        (this.primary, FieldSize, Eigenvalues) = (primary, fieldSize, copy);
        (Phases, Exponents) = (Array.AsReadOnly(phases), Array.AsReadOnly(digits));
    }

    internal static IsometryMarkedPoint Create(OEvenCharacterFamily row, OEvenJordanClass label,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(fieldSize, label.Catalog.QMod4);
        var primary = label is OEvenJordanClass.Proper proper ? proper.Canonical.Primary :
            label.Primary.Select((p, i) => (label.Inputs[i].Name, p)).ToArray();
        return new(row.Orthogonal, primary, fieldSize, eigenvalues, exponents);
    }

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) EvaluateEven(
        LaurentPolynomial degree, IReadOnlyList<SOEvenCharacterTerm> terms) =>
        new SpSpecialization(primary.Select(p => p.Orbit), FieldSize, Phases, Exponents).SumEvenOrthogonal(degree, terms);
}
