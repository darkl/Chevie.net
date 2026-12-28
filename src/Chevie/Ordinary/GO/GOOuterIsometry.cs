namespace Chevie;

// OddFieldTraces.ts: ordered odd-total-defect columns on two odd fixed spaces (MIT).
internal static class GOOuterIsometry
{
    internal static IReadOnlyList<GSOValueLocalization.Trace> Compute(SOEvenCharacterFamily row, int extension,
        GOJordanClass label, int budget)
    {
        var mark = (GOClassMark.SquareOuter)label.RationalMarks[0];
        var first = row.Positive ?? row.Negative;
        var second = row.Positive == null ? null : row.Negative;
        var left = first?.Fourier ?? new SpSymbolFourier([], []);
        var right = row.Constituent == 1 && second != null ?
            new SpSymbolFourier(second.Symbol.Lower, second.Symbol.Upper) : second?.Fourier ?? new([], []);
        var free = SOEvenJordanExpansion.Linear(row.Factors, budget);
        var green = new OrthogonalGreen();
        var linear = new SpTorusGreen();
        var weyl = new SignedCharacters();
        var primary = label.Primary.Select(p => (p.Name, p.Block)).ToArray();
        var degrees = primary.ToDictionary(p => p.Name, p => p.Block.Degree);
        var sums = new GSpTermCollector(budget, sort: false);
        var flags = new Dictionary<string, bool>(StringComparer.Ordinal);
        var count = 0; var columns = 0;
        foreach (var (x, h, a) in left.Columns(budget))
            foreach (var (y, k, b) in right.Columns(budget))
            {
                if ((h + k) % 2 == 0 || h + k < 0) continue;
                var d = h + k; var e = h - k;
                foreach (var (cx, wx) in SignedCharacterExpansion.Terms(weyl, x, h < 0))
                    foreach (var (cy, wy) in SignedCharacterExpansion.Terms(weyl, y, k < 0))
                    {
                        if (++columns * free.Length > budget)
                            throw new InvalidOperationException("The outer Fourier expansion exceeds maximumTerms.");
                        if (d * d > mark.Positive.Dimension || e * e > mark.Negative.Dimension ||
                            d > 1 && mark.Positive.Choice.Identity || Math.Abs(e) > 1 && mark.Negative.Choice.Identity) continue;

                        var core = SOEvenExpansionCycle.From(cx, -2).Concat(SOEvenExpansionCycle.From(cy, -1)).ToArray();
                        var seed = Power(label.Catalog.WittSign * ReciprocalSupply.ProfileWittSign(label.Profile.Primary) *
                            mark.NegativeDiscriminantSign, (d - 1) / 2) *
                            Power(mark.NegativeDiscriminantSign, (Math.Abs(e) - 1) / 2 + (e < 0 ? 1 : 0));
                        foreach (var extra in free)
                        {
                            var shape = core.Concat(extra.Cycles).ToArray();
                            var cycles = shape.Select(c => new SpTorusPoints.Cycle(c.Length, c.Sign,
                                c.Factor >= 0 ? row.Factors[c.Factor].Character : c.Factor == -1 ? "@negative" : string.Empty)).ToArray();
                            var blocks = primary.Select(p => new SpTorusPoints.Block(p.Block.Multiplicity, p.Block.Degree,
                                p.Block.Sign, p.Name, null, linear.Linear(p.Block))).ToList();
                            Append(mark.Positive, 1, d); Append(mark.Negative, -1, Math.Abs(e));
                            var weight = 2 * a * b * wx * wy * extra.Coefficient * extension * row.InductionSign * seed;
                            foreach (var t in SpTorusPoints.MatchBlocks(blocks, cycles, budget, LaurentPolynomial.One))
                            {
                                if (++count > budget) throw new InvalidOperationException("The outer orthogonal sum exceeds maximumTerms.");
                                var transport = e < 0 ? t.Atoms.Where(p => p.Root == -1).Aggregate(1, (s, p) => s * p.TorusSign) : 1;
                                var (arguments, _) = OrthogonalCharacterArithmetic.Arguments(t.Atoms, row.Factors, degrees);
                                var (sign, minusOne, quadratic) = OrthogonalCharacterArithmetic.Spinor(primary,
                                    mark.Negative.Rank, mark.NegativeDiscriminantSign, t.Atoms, paired: true, row.SpinorTwist);
                                var args = arguments.Select(a => CharacterArguments.Multiply(a.Select(GSOArguments.FromPower))).ToArray();
                                var powers = quadratic.Select(p => new GSpCharacterPower(new CharacterArgument.Eigenvalue(p.Orbit,
                                    label.Primary.Single(o => o.Name == p.Orbit).FieldDegree), p.Exponent)).ToArray();
                                var key = GSOArguments.Key(minusOne, args, powers); flags[key] = minusOne;
                                sums.Add(weight * t.Coefficient * sign * transport, args, powers, key);
                            }
                            void Append(SOOddBlock block, int root, int defect) =>
                                blocks.Add(new(block.Rank - defect * defect / 2, 1, null, null, root,
                                    parts => green.Value(block.Choice, defect, parts)));
                        }
                    }
            }
        return sums.Terms((key, c, a, p) => new GSOValueLocalization.Trace(c, a, p, flags[key]));
    }
    private static int Power(int sign, int exponent) => exponent % 2 == 0 ? 1 : sign;
}
