namespace Chevie;

// One principal matching path for standalone tori and ordinary Fourier columns.
internal static class SOEvenTorusPoints
{
    internal static IReadOnlyList<SpDeligneLusztigTerm> Match(SOEvenJordanClass label, TorusChart chart,
        OrthogonalGreen orthogonal, SpTorusGreen linear, int maximumTerms)
    {
        var blocks = new List<SpTorusPoints.Block>();
        foreach (var (name, p) in label.Primary)
            blocks.Add(new(p.Multiplicity, p.Degree, p.Sign, name, null, linear.Linear(p)));
        foreach (var (block, root) in new[] { (label.Positive, 1), (label.Negative, -1) })
            if (block != null)
                blocks.Add(new(block.Rank, 1, null, null, root, null, block.WittSign,
                    cycles => orthogonal.PrincipalTransports(block.Choice, cycles)));
        var cycles = chart.Degrees.Select((length, i) => new SpTorusPoints.Cycle(length, chart.Signs[i], chart.Characters[i])).ToArray();
        var reverse = chart.OddFrames.Aggregate(label.Orientation == SOOrientation.Odd, (odd, frame) => odd ^ frame);
        return SpTorusPoints.MatchBlocks(blocks, cycles, maximumTerms, LaurentPolynomial.One, reverse: reverse);
    }
}
