using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class DeterminantFamilyTests
{
    private sealed record Group(string Kind, int Dimension, int FieldIndex, string? Form, int KernelOrder,
        string[]? KernelCoordinates, int[][]? Frobenius);
    private sealed record Mark(int Index, int Order, int Stride, int Obstruction, int MarkCount,
        int LabelPower, int DeterminantExponent, int Stabilizer);
    private sealed record Slot(string Name, int Degree, int[] Partition, int Residue, int Copies, int Period,
        int Rotation, string[] Modulus, string[] Slope, string[] Stride);
    private sealed record Pool(int Degree, int Residue, int Required, string[] Available);
    private sealed record Entry(string Series, string Label, string Suffix, int Order, int TranslationOrder,
        int ExtensionCount, string[] Variables, int[] Permutation, Mark Mark, Slot[] Slots, Pool[] Capacities,
        string[] Invariant, string[] Multiplicity, string[] Values);
    private sealed record Sample(Group Group, string[] Fields, Entry[] Rows, Entry[] Columns);

    private static readonly Sample[] Samples = Read<Sample>("determinant-families.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedProfilesAndEveryCoefficientOnBothSides(int index)
    {
        var sample = Samples[index];
        var g = sample.Group;
        var branches = g.Kind == "type-a"
            ? OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAForm>(g.Form!, true), g.Dimension,
                g.KernelOrder, g.KernelCoordinates?.Select(x => BigInteger.Parse(x)).ToArray(), g.Frobenius)
            : OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAGroup>(g.Kind, true), g.Dimension);
        var branch = branches.Single(b => b.FieldIndex == g.FieldIndex);
        var picker = OrdinaryCharacterSelector.TypeA(branch);
        var rows = Collect(picker.Characters);
        var columns = Collect(picker.Classes);
        Check(sample.Rows, rows);
        Check(sample.Columns, columns);
        for (var i = 0; i < rows.Length; i++)
        {
            var m = sample.Rows[i].Mark;
            var r = rows[i];
            Assert.Equal((m.Index, m.Order, m.Stride), (r.Index, r.Order, r.Stride));
            Assert.Equal(Polynomial(sample.Rows[i].Invariant), r.Degree);
        }
        for (var i = 0; i < columns.Length; i++)
        {
            var m = sample.Columns[i].Mark;
            var c = columns[i];
            Assert.Equal((m.Obstruction, m.MarkCount, m.LabelPower, m.DeterminantExponent, m.Stabilizer),
                (c.Obstruction, c.MarkCount, c.LabelPower, c.DeterminantExponent, c.Stabilizer));
            Assert.Equal(Polynomial(sample.Columns[i].Invariant), c.CentralizerOrder);
        }

        CheckCompleteness(picker, rows, columns);

        void Check(Entry[] expected, IReadOnlyList<DeterminantFamily> actual)
        {
            Assert.Equal(expected.Select(e => branch.Id + e.Suffix), actual.Select(f => f.Id));
            for (var i = 0; i < expected.Length; i++)
            {
                var e = expected[i];
                var f = actual[i];
                Assert.Equal((e.Series, e.Label, e.Order), (f.Series, f.Label, f.ScalarOrder));
                Assert.Equal((e.TranslationOrder, e.ExtensionCount), (f.TranslationOrder, f.ExtensionCount));
                Assert.Equal(e.Variables, f.CentralVariables);
                Assert.Equal(e.Permutation, f.Permutation);
                Assert.Equal(e.Slots.Length, f.Slots.Count);
                for (var j = 0; j < e.Slots.Length; j++)
                {
                    var a = e.Slots[j];
                    var b = f.Slots[j];
                    Assert.Equal((a.Name, a.Degree, a.Residue, a.Copies, a.Period, a.Rotation),
                        (b.Name, b.Degree, b.Residue, b.Copies, b.Period, b.Rotation));
                    Assert.Equal(a.Partition, b.Partition);
                    Assert.Equal(Polynomial(a.Modulus), b.Modulus);
                    Assert.Equal(Polynomial(a.Slope), b.Slope);
                    Assert.Equal(Polynomial(a.Stride), b.Stride);
                }
                Assert.Equal(e.Capacities.Select(p => new DeterminantCapacity(p.Degree, p.Residue,
                    p.Required, Polynomial(p.Available))), f.Capacities);
                Assert.Equal(Polynomial(e.Multiplicity), f.Multiplicity);
                for (var j = 0; j < sample.Fields.Length; j++)
                    Assert.Equal(BigInteger.Parse(e.Values[j]), picker.Multiplicity(f.Id, BigInteger.Parse(sample.Fields[j])));
            }
        }
    }

    private static T[] Collect<T>(Func<int, int, OrdinaryPage<T>> page) where T : DeterminantFamily
    {
        var items = new List<T>();
        int? offset = 0;
        while (offset.HasValue)
        {
            var batch = page(offset.Value, 5);
            items.AddRange(batch.Items);
            offset = batch.NextOffset;
            if (offset.HasValue) Assert.Equal(items.Count, offset.Value);
        }
        Assert.Equal(items.Count, items.Select(f => (f.Series, f.Label)).Distinct().Count());
        Assert.Equal(items, page(0, items.Count).Items);
        Assert.Empty(page(items.Count, 1).Items);
        return items.ToArray();
    }

    private static void CheckCompleteness(DeterminantFamilySelector picker,
        DeterminantCharacterFamily[] rows, DeterminantClassFamily[] columns)
    {
        var zero = LaurentPolynomial.Zero;
        Assert.Equal(rows.Aggregate(zero, (s, r) => s + r.Multiplicity),
            columns.Aggregate(zero, (s, c) => s + c.Multiplicity));
        Assert.Equal(picker.GroupOrder, rows.Aggregate(zero, (s, r) => s + r.Multiplicity * r.Degree.Pow(2)));
        Assert.Equal(picker.GroupOrder, columns.Aggregate(zero, (s, c) =>
            s + c.Multiplicity * picker.GroupOrder.DivideExact(c.CentralizerOrder)));
    }

    [Fact]
    public void CompositeStabilizersAndAllFieldIndicesGiveCompleteCatalogs()
    {
        foreach (var group in Enum.GetValues<TypeAGroup>())
        foreach (var branch in OrdinaryCharacterSelector.TypeABranches(group, 4))
        {
            var picker = OrdinaryCharacterSelector.TypeA(branch);
            CheckCompleteness(picker, Collect(picker.Characters), Collect(picker.Classes));
        }
    }

    [Fact]
    public void TheProjectiveImageAtFiveHasTheDegreesAndClassSizesOfA5()
    {
        var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.PSL, 2).Single(b => b.Admits(5));
        var picker = OrdinaryCharacterSelector.TypeA(branch);
        var rows = Collect(picker.Characters);
        var columns = Collect(picker.Classes);
        Assert.Equal((Rational)60, picker.GroupOrder.Evaluate(5));
        Assert.Equal<Rational>([1, 3, 3, 4, 5], rows.SelectMany(r =>
            Enumerable.Repeat(r.Degree.Evaluate(5), (int)picker.Multiplicity(r.Id, 5))).Order());
        Assert.Equal<Rational>([1, 12, 12, 15, 20], columns.SelectMany(c =>
            Enumerable.Repeat(60 / c.CentralizerOrder.Evaluate(5), (int)picker.Multiplicity(c.Id, 5))).Order());
    }

    [Fact]
    public void HandlesDistinctPrimeFactorsAndIntegralChangesOfCentralBasis()
    {
        var mixed = OrdinaryCharacterSelector.TypeABranches(TypeAForm.Unitary, 6, 3, [1], [[-1]])
            .Single(b => b.Admits(5));
        var picker = OrdinaryCharacterSelector.TypeA(mixed);
        var rows = Collect(picker.Characters);
        Assert.Contains(rows, r => r.ScalarOrder == 6 && r.Order == 2 && r.Stride == 3);
        CheckCompleteness(picker, rows, Collect(picker.Classes));

        // Conjugating the involution diag(1,−1) leaves the central torus order q²−1.
        var torus = OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 1, 1,
            frobenius: [[1, 2000000000], [0, -1]]).Single(b => b.Admits(3));
        var rankOne = OrdinaryCharacterSelector.TypeA(torus);
        Assert.Equal(LaurentPolynomial.Variable.Pow(2) - 1, rankOne.GroupOrder);
        CheckCompleteness(rankOne, Collect(rankOne.Characters), Collect(rankOne.Classes));
    }

    [Fact]
    public void ValidatesBranchBeforeCapacityAndCountsLargeFieldsWithoutCyclotomicLimits()
    {
        var branches = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SL, 2);
        var p = (BigInteger.One << 61) - 1;
        var picker = OrdinaryCharacterSelector.TypeA(branches.Single(b => b.Admits(p)));
        var first = picker.Characters(limit: 1).Items[0];
        Assert.Equal((p - 3) / 2, picker.Multiplicity(first.Id, p));
        Assert.Equal(BigInteger.Zero, picker.Multiplicity(first.Id, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => picker.Multiplicity(first.Id, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => picker.Multiplicity(first.Id, 15));
        Assert.Throws<ArgumentException>(() => picker.Multiplicity(first.Id + "x", p));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.TypeA(branches[0]).Multiplicity(first.Id, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => picker.Classes(-1));
        Assert.Throws<ArgumentOutOfRangeException>(() => picker.Characters(1, int.MaxValue));
        Assert.Throws<ArgumentNullException>(() => OrdinaryCharacterSelector.TypeA(null!));
    }
}
