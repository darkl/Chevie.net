namespace Chevie;

// GSOCharacterExpression.ts and GSONonsquareTerms.ts (MIT, PROVENANCE.md).
internal static class GSOArguments
{
    internal static readonly CharacterArgument Mu = new CharacterArgument.Eigenvalue("mu", 1);
    internal static CharacterArgument Root(GSOJordanClass label) =>
        new CharacterArgument.Eigenvalue("c", label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Square ? 1 : 2);

    internal static CharacterArgument FromPower(SpDeterminantPower p)
    {
        CharacterArgument value = p.Root is int unit ? unit == 1 ? CharacterArguments.One : CharacterArguments.MinusOne :
            new CharacterArgument.Eigenvalue(p.Orbit!, p.FieldDegree);
        if (p.NormFromDegree is int from && p.NormToDegree is int to)
        {
            if (p.InvertedInNorm)
            {
                if (p.FrobeniusPower != 0) value = new CharacterArgument.Frobenius(value, p.FrobeniusPower);
                value = new CharacterArgument.Norm(CharacterArguments.Power(value, -1), from, to);
            }
            else
            {
                value = new CharacterArgument.Norm(value, from, to);
                if (p.FrobeniusPower != 0) value = new CharacterArgument.Frobenius(value, p.FrobeniusPower);
            }
        }
        else if (p.FrobeniusPower != 0) value = new CharacterArgument.Frobenius(value, p.FrobeniusPower);
        return CharacterArguments.Power(value, p.Exponent);
    }

    internal static LaurentPolynomial ScalarOffset(SOEvenCharacterFamily row)
    {
        var rank = row.Positive != null ? row.Negative?.Rank ?? 0 : 0;
        var sign = row.Positive != null && row.Negative?.WittSign == -1 ? 1 : 0;
        if (row.SpinorTwist) { rank += row.Dimension / 2; if (row.WittSign == -1) sign++; }
        return ((LaurentPolynomial.Variable - 1) * rank + 2 * sign) * new Rational(1, 2);
    }

    internal static CharacterArgument Frobenius(GSOJordanClass label, CharacterArgument value, int power) =>
        CharacterArguments.Frobenius(value, power, name => label.Primary.FirstOrDefault(p => p.Name == name),
            label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Square ? CharacterArguments.One : Mu);

    internal static GSpCharacterPower[] FullSpinor(GSOJordanClass label)
    {
        var cycles = new List<SpTorusPoints.Cycle>();
        var point = new List<CharacterArgument>();
        foreach (var p in label.Primary)
            for (var i = 0; i < p.Block.Multiplicity; i++)
            {
                cycles.Add(new(p.Degree, p.Sign, GSpArguments.Quadratic));
                point.Add(new CharacterArgument.Eigenvalue(p.Name, p.FieldDegree));
            }
        if (label.Exchanged is { } block)
            for (var i = 0; i < block.Rank; i++)
            {
                cycles.Add(new(2, i == 0 ? block.WittSign : 1, GSpArguments.Quadratic));
                point.Add(Root(label));
            }
        return GSpArguments.Orthogonal(Mu, label.Catalog.WittSign, label.Orientation == SOOrientation.Odd, cycles, point);
    }

    internal static SpTorusPoints.Cycle[] Cycles(SOEvenCharacterFamily row, IReadOnlyList<SOEvenExpansionCycle> cycles,
        Func<SOEvenExpansionCycle, bool>? selected = null) =>
        cycles.Select(c => new SpTorusPoints.Cycle(c.Length, c.Sign, selected != null ?
            selected(c) ? GSpArguments.Quadratic : string.Empty :
            c.Factor >= 0 ? row.Factors[c.Factor].Character : c.Factor == -1 ? GSpArguments.Quadratic : string.Empty)).ToArray();

    internal static string Key(bool minusOne, CharacterArgument[] arguments, GSpCharacterPower[] powers) =>
        CharacterArguments.Encode(minusOne, arguments.Select(a => a.Key).ToArray(),
            powers.Select(p => new[] { p.Argument.Key, CharacterArguments.PolynomialKey(p.Exponent) }).ToArray());
}
