namespace Chevie;

internal static class GSpLocalization
{
    internal static IReadOnlyList<GSpCharacterTerm> Expand(GSpCharacterFamily row, GSpJordanClass label, int residue, int budget)
    {
        if (row.TwistStabilizer == 2 && label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare) return [];
        var negative = row.NegativeSymbol == null ? null : new SpOrthogonalSymbol(row.NegativeSymbol.Upper, row.NegativeSymbol.Lower);
        return negative is { IsUniform: false } ? Paired(row, label, negative, residue, budget) : Uniform(row, label, budget);
    }

    private static IReadOnlyList<GSpCharacterTerm> Uniform(GSpCharacterFamily row, GSpJordanClass label, int budget)
    {
        var positive = row.PositiveSymbol.Rank == 0 ? null : new SpResidualCharacter(row.PositiveSymbol.Rank, row.PositiveSymbol.Index);
        var choices = SpLeviExpansion.TorusChoices(row.Factors, positive, GSpMatching.LocalLimit(label), budget);
        var core = row.NegativeSymbol is { } n ? new SOEvenFixedCharacter(n.Rank, row.NegativeWittSign!.Value, n.Index) : null;
        var negative = core?.TorusProjection(budget).ToArray() ?? [new SOEvenFourierTerm(Rational.One, [])];
        var linearRank = row.Factors.Sum(f => checked(f.Degree * f.Multiplicity));
        var (_, sign) = SpCharacterDomain.LinearFactors(row.Factors, linearRank);
        sign *= row.NegativeWittSign ?? 1;
        var collector = new GSpTermCollector(budget, sort: true);
        var green = new SpTorusGreen();
        var cycles = new List<SpTorusPoints.Cycle>();
        var used = 0;
        Visit(0, Rational.One, default);
        return collector.Terms();

        void Visit(int index, Rational weight, SpTraceSeries series)
        {
            if (index < choices.Length)
            {
                foreach (var choice in choices[index])
                {
                    var count = cycles.Count;
                    cycles.AddRange(choice.Cycles);
                    Visit(index + 1, weight * choice.Weight, choice.Series);
                    cycles.RemoveRange(count, cycles.Count - count);
                }
                return;
            }
            foreach (var term in negative)
            {
                if (++used > budget) throw new InvalidOperationException("The complete GSp torus expansion exceeds maximumTerms.");
                var count = cycles.Count;
                cycles.AddRange(term.Cycles.Select(c => new SpTorusPoints.Cycle(c.Length, c.Sign, GSpArguments.Quadratic)));
                foreach (var position in GSpMatching.Match(label, green, cycles, budget, series))
                {
                    var arguments = GSpArguments.Determinants(label, row.Factors, cycles, position.Point);
                    var powers = core == null ? [] : GSpArguments.Orthogonal(label, core.WittSign,
                        term.ReverseOrthogonalFrame, cycles, position.Point, keepUnits: core.Rank == 1);
                    // The native plane is a fixed free generator before the public projection.
                    // Keep its position in the collection key, even for a unit argument.
                    var keyArguments = core?.Rank == 1 ? arguments.Take(row.Factors.Count)
                        .Append(position.Point[cycles.FindIndex(c => c.Character == GSpArguments.Quadratic)])
                        .Append(arguments[^1]) : arguments.AsEnumerable();
                    var key = string.Join('|', keyArguments.Select(a => a.Key));
                    if (core is { Rank: > 1 }) key += GSpArguments.PhaseKey(powers);
                    collector.Add(position.Coefficient * weight * term.Coefficient * sign, arguments, powers, key);
                }
                cycles.RemoveRange(count, cycles.Count - count);
            }
        }
    }

    private static IReadOnlyList<GSpCharacterTerm> Paired(GSpCharacterFamily row, GSpJordanClass label,
        SpOrthogonalSymbol negative, int residue, int budget)
    {
        var shape = GSpMatching.SquareShape(label);
        var positive = row.PositiveSymbol.Rank == 0 ? null : new SpResidualCharacter(row.PositiveSymbol.Rank, row.PositiveSymbol.Index);
        var (_, leviSign) = SpCharacterDomain.LinearFactors(row.Factors, row.Factors.Sum(f => checked(f.Degree * f.Multiplicity)));
        var outer = SpLeviExpansion.LinearExpansion(row.Factors, budget);
        var degrees = shape.Primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
        var collector = new GSpTermCollector(budget, sort: false);
        var green = new SpTorusGreen();
        var used = 0;
        foreach (var core in SpInvolutionExpansion.OrderedTerms(negative, positive, budget, sumTransposes: true))
        {
            if (!core.Support.Fits(shape)) continue;
            if (core.Support.HasGaussRoot) throw new ArithmeticException("The simultaneous Sp pair must have a rational Gauss coefficient.");
            foreach (var piece in outer)
            {
                if (++used > budget) throw new InvalidOperationException("The complete paired GSp expansion exceeds maximumTerms.");
                SpTorusPoints.Cycle[] cycles = [.. piece.Cycles, .. core.Positive.Cycles, .. core.Negative.Cycles];
                var start = cycles.Length - core.Negative.Cycles.Length;
                foreach (var term in SpTorusPoints.Match(shape, green, cycles, budget, support: core.Support))
                {
                    var (sign, phase, powers) = SpInvolutionExpansion.QuadraticPhase(shape, term.Atoms, start, degrees);
                    var coefficient = term.Coefficient * core.Weight * piece.Weight * leviSign * sign;
                    if (residue == 3 && (phase + core.Support.DeltaExponent) % 2 != 0) coefficient = -coefficient;
                    collector.Add(coefficient, GSpArguments.Determinants(label, row.Factors, cycles,
                        GSpMatching.ActualPoints(label, term.Atoms)), GSpArguments.Scalar(row, label, powers));
                }
            }
        }
        return collector.Terms();
    }
}
