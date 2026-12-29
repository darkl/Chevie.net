using System.Numerics;
using static Chevie.TypeAClassPhases;

namespace Chevie;

/// <summary>A verified proper vector projection with ordered eigenvalue turns over a specified field.</summary>
public sealed class SpinVectorRepresentative
{
    /// <summary>Underlying projection with its Cayley and quadratic marks.</summary>
    public SpinVectorClass Projection { get; }
    /// <summary>Field size of the vector class.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Canonical four-element starts for catalog replay, null for directly supplied phases.</summary>
    public SpinOrbitRepresentative? Starts { get; }
    /// <summary>Reduced phases of all free primaries in input order.</summary>
    public IReadOnlyList<Rational> FreePhases { get; }
    /// <summary>Frobenius orbits in the natural linear group. A split pair gives two orbits,
    /// a unitary return gives one orbit of double degree. Primary indices start at zero.</summary>
    public IReadOnlyList<(int Primary, int Degree, bool Inverse, Rational Phase)> LinearOrbits { get; }

    // SignedSpinDomain.ts (MIT, see PROVENANCE.md). Recheck even the
    // catalog starts after expansion to distinct reciprocal primaries.
    internal SpinVectorRepresentative(SpinVectorClass projection, BigInteger fieldSize, Rational[] phases,
        SpinOrbitRepresentative? starts)
    {
        (Projection, FieldSize, Starts) = (projection, fieldSize, starts);
        if (phases.Length != projection.Primary.Count(p => p is SpinFreePrimary))
            throw new ArgumentException("Supply one phase per free primary.", nameof(phases));
        var orbits = new List<(int, int, bool, Rational)>();
        var seen = new HashSet<Rational>();
        var offset = 0;
        for (var i = 0; i < projection.Primary.Count; i++)
        {
            if (projection.Primary[i] is SpinFixedPrimary fixedBlock)
            {
                orbits.Add((i, 1, false, new Rational(1 - fixedBlock.Eigenvalue, 4)));
                continue;
            }
            var free = (SpinFreePrimary)projection.Primary[i];
            var block = free.Block;
            var phase = ModuloOne(phases[offset]);
            phases[offset++] = phase;
            SpCharacterDomain.CheckOrbit(seen, fieldSize, phase, block.Degree, block.Sign, nameof(phases));
            var digit = phase * (BigInteger.Pow(fieldSize, block.Degree) - block.Sign);
            if (!digit.IsInteger || digit.Numerator.IsEven != (free.QuadraticSign == 1))
                throw new ArgumentException("An eigenvalue has the wrong quadratic character.", nameof(phases));
            orbits.Add((i, checked((int)block.FieldDegree), false, phase));
            if (block.Sign == 1) orbits.Add((i, block.Degree, true, ModuloOne(-phase)));
        }
        FreePhases = Array.AsReadOnly(phases);
        LinearOrbits = orbits.AsReadOnly();
    }
}
