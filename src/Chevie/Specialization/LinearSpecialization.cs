using System.Numerics;

namespace Chevie;

// GeneralLinearCharacter.ts and LinearCharacterDomain.ts (MIT, see PROVENANCE.md).
internal sealed class LinearSpecialization
{
    internal CharacterPhases Pairing { get; }

    internal LinearSpecialization(TypeAJordanData label, TypeACharacterExpansion expansion, BigInteger fieldSize,
        IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
    {
        TypeAClassPhases.ValidateExtension(fieldSize);
        TypeAClassPhases.Spectrum(label, fieldSize, phases);
        expansion.CheckedSpectrum(fieldSize, exponents);
        // Even GU dual coordinates change sign only when comparing orbits.
        // Pair the original exponents with the already signed formal arguments.
        Pairing = new(fieldSize, label.Primary.Select(p => p.Orbit), phases, exponents);
    }

    internal Rational Phase(IReadOnlyList<IReadOnlyList<GLNormPower>> arguments) =>
        Pairing.Pair(arguments, p => Pairing.Power(Pairing[p.Orbit], p.FrobeniusPower, p.Exponent,
            p.OrbitDegree, p.NormDegree, false));

    // A conjugation inside a field norm commutes with the norm. An inverse
    // conjugate contributes its odd Frobenius power and exactly one sign.
    internal Rational Phase(IReadOnlyList<IReadOnlyList<GUNormPower>> arguments) =>
        Pairing.Pair(arguments, p => Pairing.Power(Pairing[p.Orbit], p.FrobeniusPower + p.InverseConjugatePower,
            p.Exponent, p.FieldDegree, p.NormDegree, p.InverseConjugatePower != 0));
}
