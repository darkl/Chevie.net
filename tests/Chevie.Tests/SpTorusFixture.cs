using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

internal static class SpTorusFixture
{
    internal sealed record Factor(int Degree, int Sign, int[] Partition);
    internal sealed record Block(string Root, int Rank, string UnipotentLabel);
    internal sealed record Cycle(int[] Indices, int Sign, string Character, string[] Modulus);
    internal sealed record Atom(string Character, string? Orbit, long FieldDegree, int Power, bool Inverted, int? Root);
    internal sealed record Term(string[] Coefficient, Atom[] Atoms);
    internal sealed record Sample(int Dimension, int[] Word, Factor[] Primary, Block[] SelfDual,
        string TypeName, Cycle[] Torus, Term[] Terms, string[] Trivial)
    {
        internal SpJordanClass Label() => new(Dimension,
            Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
            SelfDual.Select(b => new SpSelfDualBlock(SpRoot(b.Root), b.Rank, b.UnipotentLabel)).ToArray());

        internal IEnumerable<SpTorusCharacterAtom> Atoms(int point) =>
            Terms[point].Atoms.Select((a, j) => new SpTorusCharacterAtom(
                a.Character, Torus[j].Indices.Length, Torus[j].Sign, a.Orbit,
                a.Root.HasValue ? 1 : a.FieldDegree, a.Power, a.Inverted, a.Root));
    }

    internal static readonly Sample[] Samples = Read<Sample>("sp-deligne-lusztig.json");
}
