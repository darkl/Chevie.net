using static Chevie.OrdinaryCharacterSelector;

namespace Chevie;

// IntermediateTypeAExpression.ts and selection/type-a/Projector.ts (MIT, see PROVENANCE.md).
// Keep the reduced restriction separate from the validated full stabilizer.
// The symbolic trace components require neither determinant-one specialization
// nor a claim that the reduced generator is the full self-twist.
internal sealed class DeterminantTrace
{
    internal int Order { get; }
    internal LaurentPolynomial Weight { get; }
    internal int QuadraticPower { get; }
    private readonly int shift;
    private readonly int sign;
    private readonly IReadOnlyList<DeterminantCoordinate> coordinates;
    private readonly Summand[] summands;

    private sealed record Summand(LaurentPolynomial Polynomial,
        IReadOnlyList<IReadOnlyList<DeterminantNormPower>> Arguments);

    private DeterminantTrace(SLTraceComponent component, long period)
    {
        Order = component.Order;
        Weight = component.Coefficient;
        sign = 1;
        if (component.Gauss is { } gauss)
        {
            shift = checked((Order - 1) * gauss.Power);
            if (Order % 2 == 0)
            {
                QuadraticPower = gauss.Power;
                sign = gauss.InversePairSign(period);
            }
        }
        coordinates = Array.AsReadOnly(component.Coordinates.Select((x, i) =>
            new DeterminantCoordinate(component.Source.Factors[i].Degree, x.SourceCoordinate,
                x.FrobeniusPower, x.Power, x.Shift)).ToArray());
        summands = component.Source.Terms.Select(t => new Summand(t.Coefficient, Convert(t.Arguments,
            p => new(p.Orbit, p.OrbitDegree, p.NormDegree, 0, p.FrobeniusPower, p.Exponent)))).ToArray();
    }

    private DeterminantTrace(SUTraceComponent component, long period)
    {
        Order = component.Order;
        Weight = component.Coefficient;
        sign = 1;
        if (component.RegularScalar is { } scalar)
        {
            sign = scalar.DeterminantSign(period);
            if (scalar.QuadraticGauss) QuadraticPower = shift = 1;
        }
        coordinates = Array.AsReadOnly(component.Coordinates.Select((x, i) =>
            new DeterminantCoordinate(component.Source.Factors[i].Degree, x.SourceCoordinate,
                x.FrobeniusPower, x.Power, x.Shift)).ToArray());
        summands = component.Source.Terms.Select(t => new Summand(t.Coefficient, Convert(t.Arguments,
            p => new(p.Orbit, p.FieldDegree, p.NormDegree, p.InverseConjugatePower, p.FrobeniusPower, p.Exponent)))).ToArray();
    }

    private static IReadOnlyList<IReadOnlyList<DeterminantNormPower>> Convert<T>(
        IReadOnlyList<IReadOnlyList<T>> arguments, Func<T, DeterminantNormPower> power) =>
        Array.AsReadOnly(arguments.Select(a => Array.AsReadOnly(a.Select(power).ToArray())).ToArray());

    internal IEnumerable<DeterminantTerm> Terms(Cyclotomic unit)
    {
        var factor = unit.Pow(QuadraticPower) * sign;
        foreach (var term in summands)
            yield return new(Order, new(Weight * term.Polynomial, shift, factor), coordinates, term.Arguments);
    }

    internal static DeterminantTrace[] Build(TypeAFieldBranch branch, DeterminantCharacterFamily row,
        DeterminantClassFamily column, int origin, int square, int maximumTerms)
    {
        var generator = PermutationCycles.Power(row.Permutation.ToArray(), row.Stride);

        // The expanded order is the coordinate order of the ordinary expression.
        if (branch.Step == 1)
        {
            var label = new GLJordanClass(branch.Dimension, column.Expanded.Select((s, i) =>
                new GLPrimary(Name('x', i), s.Period, s.Partition.ToArray())).ToArray());
            var factors = row.Expanded.Select((s, i) =>
                new GLCharacterFactor(Name('k', i), s.Period, s.Partition.ToArray())).ToArray();
            var source = new SLCharacterExpression(label, factors, column.LabelPower, maximumTerms);
            var ordered = source.OrderedConstituent(row.Order, row.Index, generator, origin, square, maximumTerms);
            return ordered.Components.Select(c => new DeterminantTrace(c, branch.FieldIndex)).ToArray();
        }
        else
        {
            var label = new GUJordanClass(branch.Dimension, column.Expanded.Select((s, i) =>
                new GUPrimary(Name('x', i), s.Period, s.Partition.ToArray())).ToArray());
            var factors = row.Expanded.Select((s, i) =>
                new GUCharacterFactor(Name('k', i), s.Period, s.Partition.ToArray())).ToArray();
            var source = new SUCharacterExpression(label, factors, column.LabelPower, maximumTerms);
            var ordered = source.OrderedConstituent(row.Order, row.Index, generator, origin, square, maximumTerms);
            return ordered.Components.Select(c => new DeterminantTrace(c, branch.FieldIndex)).ToArray();
        }
    }
}
