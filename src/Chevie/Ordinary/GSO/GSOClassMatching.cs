namespace Chevie;

// GSOClass.ts: exchanged orthogonal Green traces and proper torus transport (MIT).
internal static class GSOClassMatching
{
    internal sealed record Term(LaurentPolynomial Coefficient, CharacterArgument[] Point);

    internal static IReadOnlyList<Term> Match(GSOJordanClass label, IReadOnlyList<SOEvenExpansionCycle> cycles,
        int height, bool reverse, OrthogonalGreen green, SpTorusGreen linear, int budget)
    {
        var exchanged = label.Exchanged;
        if (height != 0 && (exchanged == null || exchanged.Choice.Identity || 2 * exchanged.Rank < height * height)) return [];
        var blocks = new List<SpTorusPoints.Block>();
        var points = new Dictionary<SpTorusPoints.Block, Func<int, CharacterArgument>>();
        foreach (var p in label.Primary)
        {
            var block = new SpTorusPoints.Block(p.Block.Multiplicity, p.Degree, p.Sign, p.Name, null, linear.Linear(p.Block));
            blocks.Add(block);
            points.Add(block, phase =>
            {
                CharacterArgument value = new CharacterArgument.Eigenvalue(p.Name, p.FieldDegree);
                value = GSOArguments.Frobenius(label, value, phase / 2);
                return phase % 2 == 0 ? value : CharacterArguments.Product(GSOArguments.Mu, CharacterArguments.Power(value, -1));
            });
        }
        if (exchanged != null)
        {
            var local = exchanged.Choice;
            var block = new SpTorusPoints.Block(exchanged.Rank - height * height / 2, 2, null, null, 1,
                parts => (height == 0 ? green.PrincipalTransports(local, parts).Total : green.Value(local, height, parts))
                    .Substitute(LaurentPolynomial.Variable.Pow(2)), phases: 2,
                phaseParity: static (_, sign, phase) => phase == 1 && sign == -1);
            blocks.Add(block);
            points.Add(block, phase => phase == 0 ? GSOArguments.Root(label) :
                CharacterArguments.Product(CharacterArguments.MinusOne, GSOArguments.Root(label)));
        }
        var target = cycles.Select(c => new SpTorusPoints.Cycle(c.Length, c.Sign, string.Empty)).ToArray();
        return SpTorusPoints.MatchBlocks(blocks, target, budget, LaurentPolynomial.One,
            (b, _, phase) => points[b](phase), static (coefficient, point) => new Term(coefficient, point.ToArray()),
            reverse: height == 0 ? (label.Orientation == SOOrientation.Odd) ^ reverse : null);
    }
}
