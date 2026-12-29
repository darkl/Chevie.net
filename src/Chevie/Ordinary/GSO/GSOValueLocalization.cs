namespace Chevie;

// GSOCharacterExpression.ts and GSONonsquareTerms.ts (MIT, PROVENANCE.md).
internal static class GSOValueLocalization
{
    internal static IReadOnlyList<GSOCharacterTerm> Compute(GSOCharacterFamily character, GSOJordanClass label,
        int residue, int budget)
        => Array.AsReadOnly(Native(character, label, budget).Select(t => new GSOCharacterTerm(
            t.MinusOne && residue == 3 ? -t.Coefficient : t.Coefficient, t.Arguments, t.Powers)).ToArray());

    internal sealed record Trace(LaurentPolynomial Coefficient, CharacterArgument[] Arguments, GSpCharacterPower[] Powers, bool MinusOne);

    // Both determinant components use the same scalar transport once
    // the normalized isometry trace has been computed in its own frame.
    internal static Trace ScaleSquare(SOEvenCharacterTerm term, SOEvenCharacterFamily row,
        IReadOnlyList<GSpTraceOrbit> primary, CharacterArgument root, LaurentPolynomial offset)
    {
        var arguments = term.Arguments.Select((a, i) => CharacterArguments.Product(
            CharacterArguments.Multiply(a.Select(GSOArguments.FromPower)),
            CharacterArguments.Power(root, row.Factors[i].Multiplicity))).Append(GSOArguments.Mu).ToArray();
        var powers = term.QuadraticPowers.Select(p => new GSpCharacterPower(
            new CharacterArgument.Eigenvalue(p.Orbit, primary.Single(o => o.Name == p.Orbit).FieldDegree), p.Exponent)).ToList();
        if (!offset.IsZero) powers.Add(new(root, offset));
        return new(term.Coefficient, arguments, powers.ToArray(), term.QuadraticMinusOne);
    }

    internal static IReadOnlyList<Trace> Native(GSOCharacterFamily character, GSOJordanClass label, int budget)
    {
        var flags = new Dictionary<string, bool>(StringComparer.Ordinal);
        var sums = new GSpTermCollector(budget, sort: false);
        if (label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Square) Square();
        else Nonsquare();
        return sums.Terms((key, c, a, p) => new Trace(c, a, p, flags[key]));

        void Add(LaurentPolynomial coefficient, CharacterArgument[] arguments, GSpCharacterPower[] powers, bool minusOne)
        {
            var key = GSOArguments.Key(minusOne, arguments, powers);
            flags[key] = minusOne;
            sums.Add(coefficient, arguments, powers, key);
        }
        void Square()
        {
            var shape = new SOEvenJordanClass(label.Catalog.Dimension, label.Catalog.WittSign,
                label.Primary.Select(p => p.Block).ToArray(), label.Positive, label.Negative, label.Orientation);
            var root = GSOArguments.Root(label);
            var offset = GSOArguments.ScalarOffset(character.Orthogonal);
            var used = 0;
            foreach (var row in character.Restriction)
                foreach (var term in new SOEvenCharacterExpression(shape, row, budget).Terms)
                {
                    if (++used > budget) throw new InvalidOperationException("The complete square GSO expression exceeds maximumTerms.");
                    var scaled = ScaleSquare(term, row, label.Primary, root, offset);
                    Add(scaled.Coefficient, scaled.Arguments, scaled.Powers, scaled.MinusOne);
                }
        }
        void Nonsquare()
        {
            if (character.Extension == GSOExtension.Induced) return;
            var row = character.Orthogonal;
            var firstCore = row.Positive ?? row.Negative;
            var negative = row.Positive == null ? null : row.Negative;
            var left = SOEvenJordanExpansion.Single(firstCore, budget).ToArray();
            var right = SOEvenJordanExpansion.Single(negative, budget).ToArray();
            var free = SOEvenJordanExpansion.Linear(row.Factors, budget);
            if ((long)left.Length * right.Length * free.Length > budget)
                throw new InvalidOperationException("The complete nonsquare GSO expansion exceeds maximumTerms.");
            var green = new OrthogonalGreen();
            var linear = new SpTorusGreen();
            GSpCharacterPower[]? fullSpinor = null;
            GSpCharacterPower[] FullSpinor() => fullSpinor ??= GSOArguments.FullSpinor(label);
            var spinor = row.SpinorTwist ? FullSpinor() : [];
            var used = 0;
            foreach (var first in left)
                foreach (var second in right)
                    foreach (var piece in free)
                    {
                        var freeFrame = piece.Cycles.Aggregate(piece.ReverseOrthogonalFrame,
                            (odd, c) => odd ^ (c.Sign == -1 && c.Length % 2 == 0));
                        var complementFrame = first.ReverseOrthogonalFrame ^ freeFrame ^ (row.Orientation == SOOrientation.Odd);
                        var reverse = complementFrame ^ second.ReverseOrthogonalFrame;
                        var cycles = first.Cycles.Select(c => c with { Factor = -2 }).Concat(second.Cycles).Concat(piece.Cycles).ToArray();
                        var height = first.Height + second.Height;
                        var weight = first.Coefficient * second.Coefficient * piece.Coefficient * row.InductionSign *
                            (character.Extension == GSOExtension.QuadraticTwist ? -1 : 1);
                        foreach (var match in GSOClassMatching.Match(label, cycles, height, reverse, green, linear, budget))
                        {
                            if (++used > budget) throw new InvalidOperationException("The localized nonsquare GSO sum exceeds maximumTerms.");
                            if (match.Coefficient.IsZero) continue;
                            var powers = new List<GSpCharacterPower>(spinor);
                            if (negative != null && second.Height != 0)
                            {
                                var sign = row.WittSign * negative.WittSign;
                                var complement = GSpArguments.Orthogonal(GSOArguments.Mu, sign, complementFrame,
                                    GSOArguments.Cycles(row, cycles, c => c.Factor != -1), match.Point);
                                powers.AddRange(FullSpinor());
                                powers.AddRange(complement.Select(p => new GSpCharacterPower(p.Argument, -p.Exponent)));
                                if (sign == -1 && negative.WittSign == -1) powers.Add(new(GSOArguments.Mu, LaurentPolynomial.One));
                            }
                            else if (negative != null)
                                powers.AddRange(GSpArguments.Orthogonal(GSOArguments.Mu, negative.WittSign, second.ReverseOrthogonalFrame,
                                    GSOArguments.Cycles(row, cycles), match.Point));
                            var arguments = GSpArguments.Determinants(row.Factors, GSOArguments.Cycles(row, cycles),
                                match.Point, GSOArguments.Mu, GSOArguments.Mu, (value, power) => GSOArguments.Frobenius(label, value, power));
                            Add(match.Coefficient * weight * GSOExchangeSign.Sign(height, budget),
                                arguments, powers.ToArray(), height % 4 == 2);
                        }
                    }
        }
    }
}
