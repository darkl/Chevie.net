using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

internal static class SpTorusFixture
{
    internal sealed record Factor(int Degree, int Sign, int[] Partition);
    internal sealed record Block(string Root, int Rank, string UnipotentLabel);

    internal static SpJordanClass ClassOf(int dimension, Factor[] primary, Block[] selfDual) =>
        new(dimension, primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
            selfDual.Select(b => new SpSelfDualBlock(SpRoot(b.Root), b.Rank, b.UnipotentLabel)).ToArray());

    internal sealed record Mark(int Q, string[] Phases, int[] Exponents, bool Valid)
    {
        // Each array already follows its own reference order.
        internal void Check(Action<BigInteger, IReadOnlyList<Rational>, IReadOnlyList<BigInteger>> validate)
        {
            var phases = Phases.Select(Rational.Parse).ToArray();
            var exponents = Exponents.Select(k => new BigInteger(k)).ToArray();
            if (Valid) validate(Q, phases, exponents);
            else Assert.Throws<ArgumentException>(() => validate(Q, phases, exponents));
        }
    }

    internal sealed record Power(string? Orbit, long FieldDegree, int Frobenius, int? Root, int? From, int? To,
        bool Inverted, int Exponent)
    {
        internal SpDeterminantPower Value() => new(Orbit, FieldDegree, Frobenius, Root, From, To, Inverted, Exponent);
    }

    internal sealed record Cycle(int[] Indices, int Sign, string Character, string[] Modulus);
    internal sealed record Atom(string Character, string? Orbit, long FieldDegree, int Power, bool Inverted, int? Root);
    internal sealed record Term(string[] Coefficient, Atom[] Atoms);
    internal sealed record Sample(int Dimension, int[] Word, Factor[] Primary, Block[] SelfDual,
        string TypeName, Cycle[] Torus, Term[] Terms, string[] Trivial)
    {
        internal SpJordanClass Label() => ClassOf(Dimension, Primary, SelfDual);

        internal IEnumerable<SpTorusCharacterAtom> Atoms(int point) =>
            Terms[point].Atoms.Select((a, j) => new SpTorusCharacterAtom(
                a.Character, Torus[j].Indices.Length, Torus[j].Sign, a.Orbit,
                a.Root.HasValue ? 1 : a.FieldDegree, a.Power, a.Inverted, a.Root));
    }

    internal static readonly Sample[] Samples = Read<Sample>("sp-deligne-lusztig.json");
}
