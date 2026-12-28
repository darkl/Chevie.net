namespace Chevie;

// EvenCharacterExpansion.ts, OrthogonalSeries.ts and SimilitudeSeries.ts (MIT, PROVENANCE.md).
internal static class GSpArguments
{
    internal static CharacterArgument[] Determinants(GSpJordanClass label, IReadOnlyList<SpCharacterFactor> factors,
        IReadOnlyList<SpTorusPoints.Cycle> cycles, IReadOnlyList<CharacterArgument> point)
        => Determinants(factors, cycles, point, CharacterArguments.Multiplier(label.Catalog),
            CharacterArguments.Multiplier(label.Catalog), (value, power) => CharacterArguments.Frobenius(value, power, label));

    internal static CharacterArgument[] Determinants(IReadOnlyList<SpCharacterFactor> factors,
        IReadOnlyList<SpTorusPoints.Cycle> cycles, IReadOnlyList<CharacterArgument> point,
        CharacterArgument determinantMultiplier, CharacterArgument multiplier, Func<CharacterArgument, int, CharacterArgument> frobenius)
    {
        var arguments = new List<CharacterArgument>();
        var mu = determinantMultiplier;
        foreach (var factor in factors)
        {
            var values = new List<CharacterArgument>();
            for (var i = 0; i < cycles.Count; i++)
            {
                var cycle = cycles[i];
                if (cycle.Character != factor.Character) continue;
                var length = cycle.Length / factor.Degree;
                var value = point[i];
                if (length == 1 || value is CharacterArgument.Constant { Value: 1 } && mu is CharacterArgument.Constant { Value: 1 })
                    values.Add(value);
                else if (factor.Sign == 1)
                    values.Add(new CharacterArgument.Norm(value, cycle.Length, factor.Degree));
                else
                {
                    var product = new List<CharacterArgument>();
                    for (var j = 0; j < length; j++)
                    {
                        if (j % 2 != 0) product.Add(mu);
                        product.Add(CharacterArguments.Power(frobenius(value, factor.Degree * j), j % 2 == 0 ? 1 : -1));
                    }
                    values.Add(CharacterArguments.Multiply(product));
                }
            }
            arguments.Add(CharacterArguments.Multiply(values));
        }
        arguments.Add(multiplier);
        return arguments.ToArray();
    }

    internal static GSpCharacterPower[] Orthogonal(GSpJordanClass label, int sign, bool reverse,
        IReadOnlyList<SpTorusPoints.Cycle> cycles, IReadOnlyList<CharacterArgument> point, bool keepUnits = false)
        => Orthogonal(CharacterArguments.Multiplier(label.Catalog), sign, reverse, cycles, point, keepUnits);

    internal static GSpCharacterPower[] Orthogonal(CharacterArgument multiplier, int sign, bool reverse,
        IReadOnlyList<SpTorusPoints.Cycle> cycles, IReadOnlyList<CharacterArgument> point, bool keepUnits = false)
    {
        var correction = sign == -1 ? 1 : 0;
        var powers = new List<GSpCharacterPower>();
        var q = LaurentPolynomial.Variable;
        for (var i = 0; i < cycles.Count; i++)
            if (cycles[i].Character == Quadratic)
            {
                if (cycles[i].Sign == -1) correction--;
                powers.Add(new(point[i], (q.Pow(cycles[i].Length) - cycles[i].Sign) * new Rational(1, 2)));
            }
        if (correction % 2 != 0) throw new ArithmeticException("The fixed dual torus has an incompatible Witt sign.");
        LaurentPolynomial exponent = reverse ? (q - 1 + correction) * new Rational(1, 2) : correction / 2;
        if (!exponent.IsZero) powers.Add(new(multiplier, exponent));
        return keepUnits ? powers.ToArray() : powers.Where(p => p.Argument is not CharacterArgument.Constant { Value: 1 }).ToArray();
    }

    internal const string Quadratic = "$quadratic";

    internal static GSpCharacterPower[] Scalar(GSpCharacterFamily row, GSpJordanClass label,
        IReadOnlyList<SpQuadraticPower> quadratic)
    {
        var powers = quadratic.Select(p => new GSpCharacterPower(
            new CharacterArgument.Eigenvalue(p.Orbit, label.Primary.Single(c => c.Name == p.Orbit).FieldDegree), p.Exponent)).ToList();
        var exponent = row.ScalarOffset - quadratic.Aggregate(LaurentPolynomial.Zero, (s, p) => s + p.Exponent);
        CharacterArgument argument;
        if (label.SelfDual.Count != 0) argument = CharacterArguments.Root(label.Catalog, label.SelfDual[0].Root);
        else
        {
            argument = CharacterArguments.Multiplier(label.Catalog);
            exponent *= new Rational(1, 2);
        }
        if (!exponent.IsZero && argument is not CharacterArgument.Constant { Value: 1 })
            powers.Add(new(argument, exponent));
        return powers.ToArray();
    }

    internal static string PhaseKey(IEnumerable<GSpCharacterPower> powers) => CharacterArguments.Encode(
        powers.Select(p => new[] { p.Argument.Key, CharacterArguments.PolynomialKey(p.Exponent) })
            .OrderBy(p => string.Join(',', p), StringComparer.Ordinal).ToArray());
}
