namespace Chevie;

// OddFieldTraces.ts (MIT, PROVENANCE.md). O uses each discriminant mark.
// A square-multiplier GO class supplies its chosen isometry representative
// and applies the scalar and multiplier phases after this trace.
internal static class OEvenOuterTraces
{
    internal static OrthogonalCharacterSums Collect(SOEvenCharacterFamily row, int extension,
        IReadOnlyList<SpPrimary> slots, SOOddBlock positive, SOOddBlock negative, int beta, int budget)
    {
        var first = row.Positive ?? row.Negative;
        var second = row.Positive == null ? null : row.Negative;
        var free = SOEvenJordanExpansion.Linear(row.Factors, budget);
        var green = new OrthogonalGreen();
        var linear = new SpTorusGreen();
        var primary = slots.Select((p, i) => (Orbit: OrdinaryCharacterSelector.Name('x', i), Block: p)).ToArray();
        var degrees = primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
        // The positive seed includes the quadratic sign of −1. The negative
        // seed beta is the discriminant mark on the odd −1 space itself.
        var positiveSeed = row.WittSign * ReciprocalSupply.ProfileWittSign(slots) * beta;
        var sums = new OrthogonalCharacterSums(budget);
        var count = 0;
        var columns = 0;
        foreach (var core in SOEvenJordanExpansion.OrderedColumns(first, second, row.Constituent, outer: true, budget))
        {
            if ((long)++columns * free.Length > budget)
                throw new InvalidOperationException("The outer Fourier expansion exceeds maximumTerms.");
            var d = core.Defects[0];
            var e = core.Defects[1];
            if (d * d > positive.Dimension || e * e > negative.Dimension ||
                d > 1 && positive.Choice.Identity || Math.Abs(e) > 1 && negative.Choice.Identity) continue;

            var seed = Power(positiveSeed, (d - 1) / 2) * Power(beta, (Math.Abs(e) - 1) / 2 + (e < 0 ? 1 : 0));
            var weight = core.Coefficient * extension * row.InductionSign * seed;
            foreach (var extra in free)
            {
                var cycles = core.Cycles.Concat(extra.Cycles).Select(c => new SpTorusPoints.Cycle(c.Length, c.Sign,
                    c.Factor >= 0 ? row.Factors[c.Factor].Character : c.Factor == -1 ? "@negative" : string.Empty)).ToArray();
                var blocks = primary.Select(p => new SpTorusPoints.Block(p.Block.Multiplicity, p.Block.Degree,
                    p.Block.Sign, p.Orbit, null, linear.Linear(p.Block))).ToList();
                blocks.Add(Fixed(positive, 1, d));
                blocks.Add(Fixed(negative, -1, Math.Abs(e)));
                foreach (var t in SpTorusPoints.MatchBlocks(blocks, cycles, budget, LaurentPolynomial.One))
                {
                    if (++count > budget) throw new InvalidOperationException("The outer orthogonal sum exceeds maximumTerms.");
                    // A negative defect exchanges the two masks at −1. Each
                    // nonsplit cycle removed from that space reverses the sign.
                    var transport = e < 0 ? t.Atoms.Where(p => p.Root == -1).Aggregate(1, (s, p) => s * p.TorusSign) : 1;
                    var (arguments, key) = OrthogonalCharacterArithmetic.Arguments(t.Atoms, row.Factors, degrees);
                    var (sign, minusOne, powers) = OrthogonalCharacterArithmetic.Spinor(primary,
                        negative.Rank, beta, t.Atoms, paired: true, row.SpinorTwist);
                    sums.Add(key, weight * extra.Coefficient * t.Coefficient * sign * transport, arguments, powers, minusOne);
                }
            }
        }
        return sums;

        SpTorusPoints.Block Fixed(SOOddBlock block, int root, int defect) =>
            new(block.Rank - defect * defect / 2, 1, null, null, root,
                parts => green.Value(block.Choice, defect, parts));
    }

    private static int Power(int sign, int exponent) => exponent % 2 == 0 ? 1 : sign;
}
