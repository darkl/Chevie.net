namespace Chevie;

// Individual Sp branch of TsChevie InvolutionFourier.ts, OrderedSymbolExpansion.ts
// and InvolutionSeriesPositions.ts (MIT, see PROVENANCE.md).
internal static class SpInvolutionExpansion
{
    private sealed class Sum(SpDeterminantPower[][] arguments, SpQuadraticPower[] quadratic)
    {
        internal LaurentPolynomial Rational = LaurentPolynomial.Zero;
        internal LaurentPolynomial Gauss = LaurentPolynomial.Zero;

        internal SpInvolutionTerm Term() => new(Rational, Gauss, arguments, quadratic);
    }

    private readonly record struct Piece(SpTorusPoints.Cycle[] Cycles, Rational Weight);
    private readonly record struct Core(Piece Positive, Piece Negative, SpInvolutionSupport Support, Rational Weight);

    internal static (LaurentPolynomial, IReadOnlyList<SpInvolutionBranch>) Compute(SpJordanClass label,
        SpOrthogonalSymbol negative, SpResidualCharacter? positive, IReadOnlyList<SpCharacterFactor> factors,
        int leviSign, int maximumTerms)
    {
        var outer = LinearExpansion(factors, maximumTerms);
        var traceDegrees = label.Primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
        var green = new SpTorusGreen();
        var degree = LaurentPolynomial.Zero;
        var indices = new Dictionary<(string Arguments, string Phase), int>();
        var sums = new[] { new List<Sum>(), new List<Sum>() };
        var count = 0;
        foreach (var core in OrderedTerms(negative, positive, maximumTerms))
        {
            var support = core.Support;
            if (!support.Fits(label)) continue;
            foreach (var piece in outer)
            {
                if (++count > maximumTerms)
                    throw new InvalidOperationException("The combined torus expansion exceeds maximumTerms.");
                SpTorusPoints.Cycle[] cycles = [.. piece.Cycles, .. core.Positive.Cycles, .. core.Negative.Cycles];
                var weight = core.Weight * piece.Weight * leviSign;
                if (support.TotalRank == 0)
                {
                    var lengths = cycles.Select(c => c.Length * c.Sign).ToArray();
                    var (sign, value) = SpTorusGreen.SpDegree(label.Dimension / 2, lengths);
                    degree += weight * sign * value;
                }
                var start = cycles.Length - core.Negative.Cycles.Length;
                foreach (var term in SpTorusPoints.Match(label, green, cycles, maximumTerms,
                    support: support))
                {
                    var (key, arguments) = SpLeviExpansion.Determinants(term, factors, traceDegrees);
                    var (sign, power, quadratic) = QuadraticPhase(label, term.Atoms, start, traceDegrees);
                    var tuple = (key, string.Join(',', quadratic.Select(p => p.Orbit)));
                    if (!indices.TryGetValue(tuple, out var index))
                    {
                        if (indices.Count >= maximumTerms)
                            throw new InvalidOperationException("The number of argument tuples exceeds maximumTerms.");
                        indices.Add(tuple, index = indices.Count);
                        foreach (var branch in sums) branch.Add(new(arguments, quadratic));
                    }

                    power += support.DeltaExponent;
                    var value = term.Coefficient * weight * sign;
                    for (var i = 0; i < 2; i++)
                    {
                        var sum = sums[i][index];
                        var contribution = i == 1 && power % 2 != 0 ? -value : value;
                        if (support.HasGaussRoot) sum.Gauss += contribution;
                        else sum.Rational += contribution;
                    }
                }
            }
        }
        var branches = sums.Select((branch, i) => new SpInvolutionBranch(1 + 2 * i,
            i == 1 && negative.Rank % 2 != 0 ? -negative.WittSign : negative.WittSign,
            branch.Where(s => !s.Rational.IsZero || !s.Gauss.IsZero).Select(s => s.Term()))).ToArray();
        return (degree, Array.AsReadOnly(branches));
    }

    // Quadratic characters are invariant under Frobenius and inversion. Only
    // odd relative lengths survive, and two copies at one primary cancel.
    private static (int Sign, int Power, SpQuadraticPower[] Powers) QuadraticPhase(SpJordanClass label,
        IReadOnlyList<SpTorusCharacterAtom> atoms, int start, IReadOnlyDictionary<string, int> traceDegrees)
    {
        var sign = 1;
        var power = 0;
        var odd = new HashSet<string>();
        for (var i = start; i < atoms.Count; i++)
        {
            var atom = atoms[i];
            if (atom.Root == -1)
            {
                sign *= atom.TorusSign;
                power += atom.TorusDegree;
            }
            else if (atom.Orbit is string orbit && atom.TorusDegree / traceDegrees[orbit] % 2 != 0)
            {
                if (!odd.Add(orbit)) odd.Remove(orbit);
            }
        }
        var powers = label.Primary.Where(p => odd.Contains(p.Orbit)).Select(p => new SpQuadraticPower(p.Orbit,
            new Rational(1, 2) * (LaurentPolynomial.Variable.Pow(p.Block.Degree) - p.Block.Sign))).ToArray();
        return (sign, power, powers);
    }

    private static Piece[] LinearExpansion(IReadOnlyList<SpCharacterFactor> factors, int maximumTerms)
    {
        Piece[] outer = [new([], Rational.One)];
        foreach (var choices in SpLeviExpansion.TorusChoices(factors, null, 0, maximumTerms))
            outer = (from prior in outer
                     from choice in choices
                     select new Piece([.. prior.Cycles, .. choice.Cycles], prior.Weight * choice.Weight)).ToArray();
        return outer;
    }

    private static IEnumerable<Core> OrderedTerms(SpOrthogonalSymbol negative,
        SpResidualCharacter? positive, int maximumTerms)
    {
        var weyl = new SignedCharacters();
        var count = 0;
        var family = positive?.Family ?? SpSymbolFourier.RankZero;
        // Keep both Fourier choices until the local supports and cycle
        // signs are known. Their order fixes the first occurrence of each tuple.
        foreach (var (first, a, firstWeight) in family.Columns(maximumTerms))
        foreach (var (second, b, secondWeight) in negative.Family.Columns(maximumTerms))
        {
            var support = new SpInvolutionSupport(a, b);
            var rightTwist = b + (b < 0 ? 1 : 0) + 1;
            var coefficient = firstWeight * secondWeight;
            foreach (var left in SignedTerms(weyl, first, (a + b) % 2 != 0))
            foreach (var right in SignedTerms(weyl, second, rightTwist % 2 != 0))
            {
                if (++count > maximumTerms)
                    throw new InvalidOperationException("The ordered symbol expansion exceeds maximumTerms.");
                yield return new(left, right, support, coefficient * left.Weight * right.Weight);
            }
        }
    }

    // Positive cycles precede negative cycles within each signed Weyl type.
    private static IEnumerable<Piece> SignedTerms(SignedCharacters weyl, Bipartition shape, bool twist)
    {
        foreach (var pair in weyl.Bipartitions(shape.Positive.Sum() + shape.Negative.Sum()))
        {
            var trace = weyl.Character(shape, pair);
            if (trace.IsZero) continue;
            if (twist && pair.Negative.Length % 2 != 0) trace = -trace;
            var cycles = pair.Positive.Concat(pair.Negative.Select(n => -n))
                .Select(SpTorusPoints.Cycle.Residual).ToArray();
            yield return new(cycles, new Rational(trace, pair.Centralizer()));
        }
    }
}
