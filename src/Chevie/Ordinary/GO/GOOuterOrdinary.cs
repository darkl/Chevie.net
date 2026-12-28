namespace Chevie;

// GOOuterOrdinary.ts: marked fork transform and original-coordinate spinor transport (MIT).
internal static class GOOuterOrdinary
{
    private sealed record Fork(Rational Weight, SOEvenExpansionCycle[] Cycles);
    internal static IReadOnlyList<GSOValueLocalization.Trace> Compute(GSOCharacterFamily character, int extension,
        GOJordanClass label, int budget)
    {
        if (character.Extension == GSOExtension.Induced) return [];
        var row = character.Orthogonal;
        var first = row.Positive ?? row.Negative;
        var second = row.Positive == null ? null : row.Negative;
        var averages = GOOuterAverages.Create(row.SpinorTwist ? second : first, row.WittSign, label, budget);
        var forks = Forks(row.SpinorTwist ? first : second, budget);
        var free = SOEvenJordanExpansion.Linear(row.Factors, budget);
        if ((long)forks.Count * free.Length > budget)
            throw new InvalidOperationException("The outer torus expansion exceeds maximumTerms.");
        var parity = row.Orientation == SOOrientation.Odd ? 1 : 0;
        var correction = (row.WittSign == -1 ? 1 : 0) + (second?.WittSign == -1 ? 1 : 0);
        var shifts = new List<LaurentPolynomial>();
        if (row.SpinorTwist)
            foreach (var f in row.Factors)
            {
                if (f.Sign == -1) { parity += (f.Degree - 1) * f.Multiplicity; correction -= f.Multiplicity; }
                shifts.Add((LaurentPolynomial.Variable.Pow(f.Degree) - f.Sign) * new Rational(1, 2));
            }
        var multiplier = row.SpinorTwist ? new Rational(correction, 2) : Rational.Zero;
        var sign = extension * (int)character.Extension * row.InductionSign *
            (row.SpinorTwist && parity % 2 != 0 ? -1 : 1);
        var sums = new GSpTermCollector(budget, sort: false);
        var flags = new Dictionary<string, bool>(StringComparer.Ordinal);
        var used = 0;
        foreach (var average in averages)
            foreach (var fork in forks)
                foreach (var factor in free)
                {
                    var cycles = fork.Cycles.Concat(factor.Cycles).ToArray();
                    var target = cycles.Select(c => new SpTorusPoints.Cycle(c.Length, c.Sign, string.Empty)).ToArray();
                    var weight = fork.Weight * factor.Coefficient * sign;
                    SpTorusPoints.VisitBlocks(average.Blocks, target,
                        (b, _, phase) => Point(b, phase), (point, indices, multiplicity, _, _) =>
                        {
                            if (++used > budget) throw new InvalidOperationException("The outer marked allocation exceeds maximumTerms.");
                            var value = average.Trace();
                            if (value.IsZero) return true;
                            var args = Arguments(row.Factors, cycles, point, indices, label);
                            var odd = new SortedSet<int>();
                            var exponent = 0; var delta = 0;
                            for (var i = 0; i < fork.Cycles.Length; i++)
                            {
                                var length = fork.Cycles[i].Length;
                                if (indices[i] == 0) { exponent += length / 2; delta += length / 2; continue; }
                                var p = label.Primary[indices[i] - 1];
                                if (p.Sign == -1) exponent += length / 2;
                                else if (length / p.Degree % 2 == 1 && !odd.Add(indices[i])) odd.Remove(indices[i]);
                            }
                            var powers = new List<GSpCharacterPower>();
                            foreach (var index in odd)
                            {
                                var p = label.Primary[index - 1];
                                powers.Add(new(new CharacterArgument.Eigenvalue(p.Name, p.FieldDegree),
                                    (LaurentPolynomial.Variable.Pow(p.Degree) - 1) * new Rational(1, 2)));
                            }
                            for (var i = 0; i < shifts.Count; i++) powers.Add(new(args[i], shifts[i]));
                            if (!multiplier.IsZero) powers.Add(new(GSOArguments.Mu, (LaurentPolynomial)multiplier));
                            var fixedPowers = powers.ToArray();
                            var minusOne = delta % 2 != 0;
                            var key = GSOArguments.Key(minusOne, args, fixedPowers); flags[key] = minusOne;
                            sums.Add(value * weight * new Rational(multiplicity) * (exponent % 2 == 0 ? 1 : -1),
                                args, fixedPowers, key);
                            return true;
                        }, commonStarts: fork.Cycles.Length);
                }
        return sums.Terms((key, c, a, p) => new GSOValueLocalization.Trace(c, a, p, flags[key]));

        CharacterArgument Point(SpTorusPoints.Block block, int phase)
        {
            if (block.SelfDual)
                return phase == 0 ? new CharacterArgument.Eigenvalue("c", 2) :
                    CharacterArguments.Product(CharacterArguments.MinusOne, new CharacterArgument.Eigenvalue("c", 2));
            var p = label.Primary.Single(p => p.Name == block.Orbit);
            CharacterArgument x = new CharacterArgument.Eigenvalue(p.Name, p.FieldDegree);
            x = Frobenius(x, phase / 2, label);
            return phase % 2 == 0 ? x : CharacterArguments.Product(GSOArguments.Mu, CharacterArguments.Power(x, -1));
        }
    }

    private static CharacterArgument Frobenius(CharacterArgument x, int power, GOJordanClass label) =>
        CharacterArguments.Frobenius(x, power, name => label.Primary.FirstOrDefault(p => p.Name == name), GSOArguments.Mu);

    private static CharacterArgument[] Arguments(IReadOnlyList<SpCharacterFactor> factors,
        SOEvenExpansionCycle[] cycles, CharacterArgument[] point, int[] indices, GOJordanClass label)
    {
        var values = point.ToArray();
        var slots = cycles.ToArray();
        for (var i = 0; i < cycles.Length; i++)
        {
            var slot = cycles[i];
            if (slot.Factor < 0 || slot.RelativeLength == 1) continue;
            var factor = factors[slot.Factor];
            if (indices[i] == 0)
                values[i] = factor.Degree % 2 == 1 ? CharacterArguments.Power(
                    CharacterArguments.Product(CharacterArguments.MinusOne, GSOArguments.Mu), slot.RelativeLength / 2) :
                    CharacterArguments.Power(values[i], slot.RelativeLength);
            else
            {
                var block = label.Primary[indices[i] - 1];
                if (factor.Degree % block.Degree != 0 || SpTorusPoints.ReturnSign(block.Sign, factor.Degree / block.Degree) != factor.Sign)
                    continue;
                values[i] = CharacterArguments.Power(values[i], slot.RelativeLength);
            }
            slots[i] = slot with { Length = factor.Degree, RelativeLength = 1 };
        }
        var target = slots.Select(c => new SpTorusPoints.Cycle(c.Length, c.Sign,
            c.Factor < 0 ? string.Empty : factors[c.Factor].Character)).ToArray();
        return GSpArguments.Determinants(factors, target, values, GSOArguments.Mu, GSOArguments.Mu,
            (x, power) => Frobenius(x, power, label));
    }

    private static IReadOnlyList<Fork> Forks(SOEvenFixedCharacter? core, int budget)
    {
        if (core == null) return [new(Rational.One, [])];
        var sign = ForkSign(core, budget);
        var rho = SpSymbolFourier.Partition(core.Symbol.Upper);
        var symmetric = new SymmetricCharacters();
        var result = new List<Fork>();
        foreach (var parts in symmetric.Partitions(core.Rank / 2))
        {
            var trace = symmetric.Character(rho, parts);
            if (trace.IsZero) continue;
            if (result.Count >= budget) throw new InvalidOperationException("The outer fork expansion exceeds maximumTerms.");
            var doubled = parts.Select(p => 2 * p).ToArray();
            result.Add(new(new Rational(sign * trace, SymmetricCharacters.Centralizer(doubled)),
                doubled.Select(k => new SOEvenExpansionCycle(k, 1, -1, k)).ToArray()));
        }
        return result.AsReadOnly();
    }

    private static int ForkSign(SOEvenFixedCharacter core, int budget)
    {
        if (!core.IsDegenerate) throw new ArgumentException("An outer fork requires a degenerate symbol.");
        if (core.Rank != 2 && core.ForkConstituent is int fork) return 2 * fork - 1;
        var difference = core.TorusProjection(budget).Where(t =>
            t.Cycles.Count == 1 && t.Cycles[0].Length == 2 && t.Cycles[0].Sign == 1)
            .Aggregate(Rational.Zero, (sum, t) => sum + t.Coefficient * (t.ReverseOrthogonalFrame ? -2 : 2));
        if (difference == Rational.One) return 1;
        if (difference == -Rational.One) return -1;
        throw new ArithmeticException("The marked torus must identify one native split fork.");
    }
}
