namespace Chevie;

// A vector restriction retains one ordered SO constituent. The dual and
// class factors use separate charts, so neither chart may sort the other.
internal static class SpinVectorRestriction
{
    internal static (string? Plus, string? Minus, IReadOnlyList<string> Choices,
        IReadOnlyList<SpinVectorSourceTerm> Terms) Compute(SpinCharacterFamily row, SpinClassFamily column,
        int maximumTerms, string? minusOneLabel)
    {
        var source = row.Sources[0];
        var vector = column.Projection;
        var free = vector.Primary.OfType<SpinFreePrimary>().Select(p => p.Block).ToArray();
        var terms = new SpinVectorArguments(column, free, maximumTerms);
        if (vector.Dimension % 2 == 1)
        {
            var label = SpinVectorColumns.Odd(vector, free, minusOneLabel);
            var expression = new SOOddCharacterExpression(label, source.Factors, Odd(source.First),
                Odd(source.Second!), maximumTerms: maximumTerms);
            foreach (var t in expression.Terms)
                terms.Add(t.Coefficient, t.Arguments, t.QuadraticPowers, t.QuadraticMinusOne);
            return (label.Positive.UnipotentLabel, minusOneLabel ?? label.Negative?.UnipotentLabel,
                label.Negative?.Labels ?? [], terms.Finish());
        }
        if (minusOneLabel != null)
            throw new ArgumentException("The proper orientation already fixes the even SO labels.", nameof(minusOneLabel));
        var even = SpinVectorColumns.Even(vector, free);
        var character = EvenCharacter(row, source, maximumTerms);
        var trace = new SOEvenCharacterExpression(even, character, maximumTerms);
        foreach (var t in trace.Terms)
            terms.Add(t.Coefficient, t.Arguments, t.QuadraticPowers, t.QuadraticMinusOne);
        return (even.Positive?.UnipotentLabel, even.Negative?.UnipotentLabel, [], terms.Finish());
    }

    private static SpResidualCharacter? Odd(SpinFixedSymbol core) =>
        core.CharacterIndex is int index ? new(core.Rank, index) : null;

    private static SOEvenFixedCharacter? Even(SpinFixedSymbol core) =>
        core.CharacterIndex is int index ? new(core.Rank, core.WittSign, index) : null;

    private static SOEvenCharacterFamily EvenCharacter(SpinCharacterFamily row, SpinSpectrum source, int maximumTerms)
    {
        var primary = source.Factors.Select(f => new SpPrimary(f.Degree, f.Sign, f.Partition.ToArray())).ToArray();
        SOOrientation? orientation = source.Orientation switch
        {
            1 => SOOrientation.Even,
            -1 => SOOrientation.Odd,
            _ => null
        };
        return new(source.Catalog.Dimension, source.Catalog.WittSign, row.Id, row.Label, row.Label.Length,
            new ReciprocalProfile(primary, 'k'), Even(source.First), Even(source.Second!), orientation,
            row.Mark.Constituent == null ? null : row.Index, maximumTerms);
    }
}

// Rewrite the separate SO letters in the reference tuple. The same Spin
// coordinate can occur as both x and −x, including on the opposite side.
internal sealed class SpinVectorArguments
{
    private readonly Dictionary<string, (string Name, long Degree, bool Negated)> letters = new(StringComparer.Ordinal);
    private readonly GSpTermCollector sums;
    private readonly HashSet<string> signed = new(StringComparer.Ordinal);

    internal SpinVectorArguments(SpinClassFamily column, SpPrimary[] free, int maximumTerms)
    {
        sums = new(maximumTerms, sort: false);
        for (var i = 0; i < free.Length; i++)
        {
            var (name, negated) = column.Reference.FreeParameters[i];
            letters.Add(OrdinaryCharacterSelector.Name('x', i), (name, free[i].FieldDegree, negated ^ (column.Marks.Side == 1)));
        }
    }

    internal void Add(LaurentPolynomial coefficient, IReadOnlyList<IReadOnlyList<SpDeterminantPower>> products,
        IReadOnlyList<SpQuadraticPower> quadratic, bool minus)
    {
        var arguments = products.Select(p => CharacterArguments.Multiply(p.Select(Argument))).ToArray();
        var powers = quadratic.Select(p => new GSpCharacterPower(Letter(p.Orbit), p.Exponent)).ToArray();
        var key = GSOArguments.Key(minus, arguments, powers);
        if (minus) signed.Add(key);
        sums.Add(coefficient, arguments, powers, key);
    }

    internal IReadOnlyList<SpinVectorSourceTerm> Finish() =>
        sums.Terms((key, c, a, p) => new SpinVectorSourceTerm(c, a, p, signed.Contains(key)));

    private CharacterArgument Letter(string orbit)
    {
        var (name, degree, negated) = letters[orbit];
        var x = new CharacterArgument.Eigenvalue(name, degree);
        return negated ? CharacterArguments.Product(CharacterArguments.MinusOne, x) : x;
    }

    private CharacterArgument Argument(SpDeterminantPower power)
    {
        if (power.Orbit == null) return GSOArguments.FromPower(power);
        var (name, _, negated) = letters[power.Orbit];
        var argument = GSOArguments.FromPower(power with { Orbit = name });
        // In odd characteristic Frobenius fixes −1 and the norm raises it
        // to the relative degree. Inversion does not change this parity.
        var degree = (power.NormFromDegree ?? 1) / (power.NormToDegree ?? 1);
        return negated && degree % 2 != 0 && power.Exponent % 2 != 0
            ? CharacterArguments.Product(CharacterArguments.MinusOne, argument) : argument;
    }
}
