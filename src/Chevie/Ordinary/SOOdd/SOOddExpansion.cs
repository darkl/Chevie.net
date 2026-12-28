namespace Chevie;

// Odd-dimensional route of OrthogonalCharacterExpression.ts (MIT, see PROVENANCE.md).
internal static class SOOddExpansion
{
    internal static (LaurentPolynomial Degree, IReadOnlyList<SOOddCharacterTerm> Terms) Compute(
        SOOddJordanClass label, IReadOnlyList<SpCharacterFactor> factors, SpResidualCharacter? positive,
        SpResidualCharacter? negative, bool spinor, int sign, int limit)
    {
        var green = new OrthogonalGreen();
        var linearGreen = new SpTorusGreen();
        var traceDegrees = label.Primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
        var linear = SpLeviExpansion.LinearExpansion(factors, limit);
        var degree = LaurentPolynomial.Zero;
        var sums = new OrthogonalCharacterSums(limit);
        var count = 0;
        foreach (var core in SOOddCore.Expand(positive, negative, limit))
        foreach (var free in linear)
        {
            if (++count > limit) throw new InvalidOperationException("The combined torus expansion exceeds maximumTerms.");
            SpTorusPoints.Cycle[] cycles = [.. core.Cycles, .. free.Cycles];
            var weight = core.Weight * free.Weight * sign;
            if (core.Height == 0)
            {
                var (inductionSign, value) = SpTorusGreen.SpDegree(label.Dimension / 2,
                    cycles.Select(c => c.Sign * c.Length).ToArray());
                degree += weight * inductionSign * value;
            }

            var d = core.PositiveDefect ?? core.Height + 1 - core.Height % 2;
            var e = core.PositiveDefect != null ? core.NegativeDefect : core.Height + core.Height % 2;
            if (core.Height == 0) (d, e) = (1, 0);
            var blocks = new List<SpTorusPoints.Block>();
            foreach (var (orbit, p) in label.Primary)
                blocks.Add(new(p.Multiplicity, p.Degree, p.Sign, orbit, null, linearGreen.Linear(p)));
            if (!Append(label.Positive.Choice, 1, d) || label.Negative == null && e != 0) continue;
            if (label.Negative is { } minus && !Append(minus.Choice, -1, e)) continue;
            var localSign = LaurentPolynomial.One;
            if (core.Height != 0)
            {
                if ((d - 1) / 2 % 2 != 0) localSign *= label.PositiveDiscriminantSign;
                if (core.Height % 2 != 0)
                    foreach (var c in free.Cycles) localSign *= c.Sign;
            }
            foreach (var term in SpTorusPoints.MatchBlocks(blocks, cycles, limit, localSign))
            {
                var (arguments, key) = OrthogonalCharacterArithmetic.Arguments(term.Atoms, factors, traceDegrees);
                var (phaseSign, minusOne, powers) = OrthogonalCharacterArithmetic.Spinor(label.Primary,
                    label.Negative?.Rank ?? 0, label.Negative?.WittSign, term.Atoms, negative != null, spinor);
                sums.Add(key, weight * term.Coefficient * phaseSign, arguments, powers, minusOne);
            }

            bool Append(OrthogonalBlockChoice block, int root, int defect)
            {
                var reserve = defect * defect / 2;
                if (block.Rank < reserve || Math.Abs(defect) > 1 && block.Identity) return false;
                if (root == 1 && block.Rank == 0) return true;
                blocks.Add(new(block.Rank - reserve, 1, null, null, root,
                    parts => green.Value(block, defect, parts), Math.Abs(defect) <= 1 ? block.WittSign : null));
                return true;
            }
        }
        return (degree, sums.Finish(t => new SOOddCharacterTerm(t.Coefficient, t.Arguments, t.Powers, t.MinusOne)));
    }
}
