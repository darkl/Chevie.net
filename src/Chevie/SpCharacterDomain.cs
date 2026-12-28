using System.Numerics;

namespace Chevie;

// TsChevie DualCharacterDomain.ts and EvenCharacterSpecialization.ts (MIT, see PROVENANCE.md).
// A dual orbit is marked once, independent of its partition size.
internal static class SpCharacterDomain
{
    internal static (IReadOnlyList<SpCharacterFactor> Factors, int Sign) LinearFactors(
        IReadOnlyList<SpCharacterFactor> factors, int linearRank)
    {
        var copy = GLOrbitLabels.Snapshot(factors, linearRank, f => (f.Character, f.Degree, f.Multiplicity),
            nameof(factors), "Dual character names must be distinct.", "The dual factors must fill the remaining rank.");
        var split = copy.Sum(f => f.Sign == 1 ? f.Multiplicity : f.Multiplicity / 2);
        return (copy, (linearRank - split) % 2 == 0 ? 1 : -1);
    }

    internal static (long Prime, int Exponent) Validate(SpJordanClass label, IReadOnlyList<(int Degree, int Sign)> coordinates,
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
    {
        var field = TypeAClassPhases.ValidateFieldSize(fieldSize);
        ValidateOrbits(label.Primary, coordinates, fieldSize, phases, exponents);
        return field;
    }

    internal static void ValidateOrbits(IReadOnlyList<(string Orbit, SpPrimary Block)> primary,
        IReadOnlyList<(int Degree, int Sign)> coordinates, BigInteger fieldSize,
        IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(phases);
        ArgumentNullException.ThrowIfNull(exponents);
        var field = PrimePower.Validate(fieldSize, native: true);
        if (field.Characteristic == 2)
            throw new ArgumentOutOfRangeException(nameof(fieldSize), "An odd prime power is required.");
        if (phases.Count != primary.Count)
            throw new ArgumentException("Supply one phase per trace orbit.", nameof(phases));
        if (exponents.Count != coordinates.Count)
            throw new ArgumentException("Supply one exponent per dual orbit.", nameof(exponents));

        var points = new HashSet<Rational>();
        for (var i = 0; i < phases.Count; i++)
        {
            var block = primary[i].Block;
            CheckOrbit(points, fieldSize, phases[i], block.Degree, block.Sign, nameof(phases));
        }

        points.Clear();
        for (var i = 0; i < exponents.Count; i++)
        {
            var (degree, sign) = coordinates[i];
            var phase = new Rational(exponents[i], BigInteger.Pow(fieldSize, degree) - sign);
            CheckOrbit(points, fieldSize, phase, degree, sign, nameof(exponents));
        }
    }

    internal static void CheckOrbit(HashSet<Rational> points, BigInteger q, Rational phase, int degree,
        int sign, string parameter)
    {
        var start = TypeAClassPhases.ModuloOne(phase);
        var current = start;
        for (var j = 0; j < degree; j++)
        {
            if (!points.Add(current) || !points.Add(TypeAClassPhases.ModuloOne(-current)))
                throw new ArgumentException("Reciprocal orbits must have full size and be disjoint.", parameter);
            current = TypeAClassPhases.ModuloOne(q * current);
        }
        if (current != TypeAClassPhases.ModuloOne(sign * start))
            throw new ArgumentException("The marked phase has the wrong signed Frobenius return.", parameter);
    }
}
