namespace Chevie;

// SignedBlockMatching.ts and SymplecticSelfDualBlocks.ts (MIT, PROVENANCE.md).
internal static class GSpMatching
{
    internal sealed record Term(LaurentPolynomial Coefficient, CharacterArgument[] Point);

    internal static int LocalLimit(GSpJordanClass label) => label.SelfDual.Count == 0 ? 0 :
        label.SelfDual[0].ReturnDegree == 2 || label.SelfDual.Count == 2 ? label.SelfDual.Min(b => b.Rank) : 0;

    internal static IReadOnlyList<Term> Match(GSpJordanClass label, SpTorusGreen green,
        IReadOnlyList<SpTorusPoints.Cycle> cycles, int budget, SpTraceSeries series)
    {
        var blocks = new List<SpTorusPoints.Block>();
        var points = new Dictionary<SpTorusPoints.Block, Func<int, CharacterArgument>>();
        foreach (var p in label.Primary)
        {
            var block = new SpTorusPoints.Block(p.Block.Multiplicity, p.Degree, p.Sign, p.Name, null, green.Linear(p.Block));
            blocks.Add(block);
            points.Add(block, phase => PrimaryPoint(label, p, phase));
        }
        var exchanged = label.SelfDual.FirstOrDefault()?.ReturnDegree == 2;
        for (var i = 0; i < label.SelfDual.Count; i++)
        {
            var b = label.SelfDual[i];
            if (b.Rank < series.LocalRank) return [];
            var local = green.SelfDual(b.Basis, series.LocalRank);
            var block = new SpTorusPoints.Block(b.Rank - series.LocalRank, b.ReturnDegree, null, null, i == 0 ? 1 : -1,
                lengths => b.ReturnDegree == 2 ? local(lengths).Substitute(LaurentPolynomial.Variable.Pow(2)) : local(lengths),
                phases: b.ReturnDegree);
            blocks.Add(block);
            var first = CharacterArguments.Root(label.Catalog, b.Root);
            points.Add(block, phase => phase == 0 ? first : CharacterArguments.Product(CharacterArguments.MinusOne, first));
        }
        var shift = series.Shift * (exchanged ? GSpExchange.Sign(series.H) : 1);
        return SpTorusPoints.MatchBlocks(blocks, cycles, budget, shift,
            (b, _, phase) => points[b](phase), static (coefficient, point) => new Term(coefficient, point.ToArray()),
            (b, cycle) => !exchanged && series.Twist && cycle.Sign < 0 && b.SelfDual != cycle.IsResidual, omitZero: true);
    }

    private static CharacterArgument PrimaryPoint(GSpJordanClass label, GSpTraceOrbit orbit, int phase)
    {
        CharacterArgument first = new CharacterArgument.Eigenvalue(orbit.Name, orbit.FieldDegree);
        first = CharacterArguments.Frobenius(first, phase / 2, label);
        return phase % 2 == 0 ? first : CharacterArguments.Product(CharacterArguments.Multiplier(label.Catalog),
            CharacterArguments.Power(first, -1));
    }

    internal static SpJordanClass SquareShape(GSpJordanClass label) => new(label.Dimension,
        label.Primary.Select(p => p.Block).ToArray(), label.SelfDual.Select((b, i) => b.Basis.AtRoot(i == 0 ? 1 : -1)).ToArray());

    internal static CharacterArgument[] ActualPoints(GSpJordanClass label, IReadOnlyList<SpTorusCharacterAtom> atoms)
    {
        return atoms.Select(atom =>
        {
            if (atom.Root is int root)
                return CharacterArguments.Root(label.Catalog, label.SelfDual[root == 1 ? 0 : 1].Root);
            var orbit = label.Primary.Single(p => p.Name == atom.Orbit);
            return PrimaryPoint(label, orbit, 2 * atom.FrobeniusPower + (atom.Inverted ? 1 : 0));
        }).ToArray();
    }
}
