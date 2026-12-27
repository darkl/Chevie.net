using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class DeterminantRepresentativeTests
{
    private sealed record Request(string Kind, int Dimension, string? Form, int KernelOrder,
        int[]? KernelCoordinates, int[][]? Frobenius);
    private sealed record Row(string Key, string[] Starts, string[] Exponents, string[] Weight,
        string ScalarWeight, int Extension, string Degree);
    private sealed record Column(string Key, string[] Starts, string[] Exponents, string[] Torus,
        string Scalar, string Centralizer, string Size);
    private sealed record Sample(Request Request, int Q, Row[] Rows, Column[] Columns);

    private static readonly Sample[] Samples = Read<Sample>("determinant-representatives.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));
    private static BigInteger[] Integers(string[] values) => values.Select(x => BigInteger.Parse(x)).ToArray();

    private static DeterminantField Open(IEnumerable<TypeAFieldBranch> branches, BigInteger q) =>
        OrdinaryCharacterSelector.TypeA(branches.Single(b => b.Admits(q))).At(q);

    [Theory]
    [MemberData(nameof(Cases))]
    public void EveryRepresentativeMatchesInOrderAndRoundTripsThroughBothInputs(int index)
    {
        var sample = Samples[index];
        var r = sample.Request;
        var branches = r.Kind == "type-a"
            ? OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAForm>(r.Form!, true), r.Dimension,
                r.KernelOrder, r.KernelCoordinates?.Select(i => new BigInteger(i)).ToArray(), r.Frobenius)
            : OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAGroup>(r.Kind, true), r.Dimension);
        var field = Open(branches, sample.Q);
        var rows = field.Characters().ToArray();
        var columns = field.Classes().ToArray();
        Assert.Equal(sample.Rows.Select(x => x.Key), rows.Select(x => x.Key));
        Assert.Equal(sample.Columns.Select(x => x.Key), columns.Select(x => x.Key));
        Assert.Equal(rows.Length, rows.DistinctBy(x => x.Key).Count());
        Assert.Equal(columns.Length, columns.DistinctBy(x => x.Key).Count());
        Assert.Equal(field.GroupOrder, rows.Aggregate(BigInteger.Zero, (s, x) => s + x.Degree * x.Degree));
        Assert.Equal(field.GroupOrder, columns.Aggregate(BigInteger.Zero, (s, x) => s + x.ClassSize));
        foreach (var coset in columns.GroupBy(x => x.Family.Obstruction))
            Assert.Equal(field.GroupOrder / field.Selector.Branch.ObstructionCount,
                coset.Aggregate(BigInteger.Zero, (s, x) => s + x.ClassSize));
        foreach (var (e, a) in sample.Rows.Zip(rows))
        {
            Assert.Equal(Integers(e.Starts), a.Starts);
            Assert.Equal(Integers(e.Exponents), a.Exponents);
            Assert.Equal(Integers(e.Weight), a.TorusWeight);
            Assert.Equal(BigInteger.Parse(e.ScalarWeight), a.ScalarWeight);
            Assert.Equal(e.Extension, a.Extension);
            Assert.Equal(BigInteger.Parse(e.Degree), a.Degree);
            Assert.Equal(e.Key, field.Character(a.Family.Id, a.Starts, a.TorusWeight, a.Extension).Key);
            Assert.Equal(e.Key, field.ReduceCharacter(a.Lift, a.TorusWeight, a.ScalarWeight, a.Family.Index).Key);
        }
        foreach (var (e, a) in sample.Columns.Zip(columns))
        {
            Assert.Equal(Integers(e.Starts), a.Starts);
            Assert.Equal(Integers(e.Exponents), a.Exponents);
            Assert.Equal(e.Torus.Select(Rational.Parse), a.Torus);
            Assert.Equal(Rational.Parse(e.Scalar), a.Scalar);
            Assert.Equal(BigInteger.Parse(e.Centralizer), a.CentralizerOrder);
            Assert.Equal(BigInteger.Parse(e.Size), a.ClassSize);
            Assert.Equal(e.Key, field.Class(a.Family.Id, a.Starts, a.Torus).Key);
            Assert.Equal(e.Key, field.ReduceClass(a.Lift, a.Scalar, a.Torus, originPower: a.Family.LabelPower).Key);
        }
        var selector = field.Selector;
        foreach (var family in selector.Characters(limit: 500).Items)
            Assert.Equal(selector.Multiplicity(family.Id, sample.Q), field.Characters(family.Id).Count());
        foreach (var family in selector.Classes(limit: 500).Items)
            Assert.Equal(selector.Multiplicity(family.Id, sample.Q), field.Classes(family.Id).Count());
    }

    [Theory]
    [InlineData(TypeAForm.Linear, 1)]
    [InlineData(TypeAForm.Unitary, -1)]
    public void NonliftingCubicLabelsAndOriginTransport(TypeAForm form, int step)
    {
        var field = Open(OrdinaryCharacterSelector.TypeABranches(form, 6, 2), 18 + step);
        var row = field.ReduceCharacter(Blocks(0, 6, 12, 2, 8, 14), scalarWeight: -6);
        Assert.Equal(row.Key, field.ReduceCharacter(Blocks(8, 4, 14, 10, 2, 16), scalarWeight: -18).Key);
        Assert.Equal(BigInteger.Zero, row.ScalarWeight);
        Assert.Equal(3, row.Family.Order);
        Assert.Equal(row.Key, field.Character(row.Family.Id, [3, 15]).Key);
        var scalar = new Rational(1, 36);
        DeterminantPrimary[] lift = [new(1, 0, 3), new(1, 1, 3)];
        var c = field.ReduceClass(lift, scalar);
        Assert.Equal(1, c.Family.Obstruction);
        Assert.Equal(3, c.Family.MarkCount);
        Assert.Equal(c.Key, field.ReduceClass([new(1, 1, 3), new(1, 2, 3)], new Rational(3, 36)).Key);
        var shifted = field.ReduceClass(lift, scalar, labelPower: 1);
        Assert.NotEqual(c.Key, shifted.Key);
        Assert.Equal(shifted.Key, field.ReduceClass(lift, scalar, originPower: -2).Key);
    }

    private static DeterminantPrimary[] Blocks(params int[] exponents) =>
        exponents.Select(k => new DeterminantPrimary(1, k, 1)).ToArray();

    [Theory]
    [InlineData(TypeAForm.Linear, 1)]
    [InlineData(TypeAForm.Unitary, -1)]
    public void CentralCoordinatesBreakTiesAndWeightCorrectionsSurviveReduction(TypeAForm form, int step)
    {
        var ties = Open(OrdinaryCharacterSelector.TypeABranches(form, 4, 4, [3], [[step]]), 4 + step);
        var tied = ties.ReduceClass([new(1, 1, 2), new(1, 3, 2)], 0, [0]);
        Assert.Equal(new Rational(1, 4), Assert.Single(tied.Torus));
        Assert.Equal(tied.Key, ties.Class(tied.Family.Id, [2]).Key);

        var field = Open(OrdinaryCharacterSelector.TypeABranches(form, 2, 2, [1, 1], [[0, 1], [1, 0]]), 3);
        var period = 3 - step;
        var row = field.ReduceCharacter(Blocks(0, 1), [1, 0], -1);
        Assert.Equal(row.Key, field.ReduceCharacter(Blocks(0, 1), [0, 3], -1 + step * period).Key);
        var t = new Rational(1, 4);
        var s = new Rational(1, 2 * period);
        var c = field.ReduceClass(Blocks(0, 1), s, [t, t]);
        Assert.Equal(c.Key, field.ReduceClass(Blocks(period / 2, 1 + period / 2), s, [3 * t, 3 * t]).Key);
        Assert.Throws<ArgumentException>(() => field.ReduceClass(Blocks(0, 1), s, [t, 3 * t]));
        Assert.Throws<ArgumentException>(() => field.ReduceCharacter(Blocks(0, 1), [1, 0], 0));
    }

    [Theory]
    [InlineData(TypeAGroup.PSL, 7)]
    [InlineData(TypeAGroup.PSU, 5)]
    public void ProjectiveImagesIdentifyCentralClassesAndRequireExtensionZero(TypeAGroup group, int q)
    {
        var field = Open(OrdinaryCharacterSelector.TypeABranches(group, 3), q);
        var r = field.ReduceCharacter([new(1, 0, 1), new(1, 3, 2)]);
        var c = field.ReduceClass([new(1, 0, 3)], 0);
        Assert.Equal(c.Key, field.Class(c.Family.Id, [2]).Key);
        Assert.Equal(0, r.Extension);
        Assert.Throws<ArgumentException>(() => field.Character(r.Family.Id, [0, 1]));
        Assert.Throws<ArgumentException>(() => field.Character(r.Family.Id, [0, 3], extension: 1));
        Assert.Throws<ArgumentException>(() => field.ReduceCharacter([new(1, 0, 1), new(1, 1, 2)]));
    }

    [Fact]
    public void RejectsIncorrectPeriodsStabilizersDeterminantsAndResidues()
    {
        var field = Open(OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 4, 2), 5);
        var first = field.Selector.Characters().Items[0].Id;
        Assert.Throws<ArgumentException>(() => field.Character(first, [0, 1, 2, 3]));
        Assert.Throws<ArgumentException>(() => field.Character(first, [0, 0, 2, 3]));
        Assert.Throws<ArgumentException>(() => field.Character(first, [0, 1, 2, 4]));
        Assert.Throws<ArgumentException>(() => field.ReduceCharacter([new(4, 0, 1)]));
        Assert.Throws<ArgumentException>(() => field.ReduceClass([new(1, 0, 4)], new Rational(1, 8)));
        Assert.Throws<ArgumentException>(() => field.ReduceCharacter([new(1, 0, 1), new(1, 1, 3)]));
        Assert.Throws<ArgumentOutOfRangeException>(() => field.Selector.At(3));
    }

    [Theory]
    [InlineData(TypeAForm.Linear, 1)]
    [InlineData(TypeAForm.Unitary, -1)]
    public void CharacteristicThreeKillsOnlyTheInfinitesimalKernel(TypeAForm form, int step)
    {
        var field = Open(OrdinaryCharacterSelector.TypeABranches(form, 6, 6, [1], [[1]]), 3);
        var family = field.Selector.Classes(limit: 1000).Items.Single(c =>
            c.Label == "1:[1]@0 | 1:[5]@0 obstruction 1 mark 0/1" && c.ScalarOrder == 1);
        var period = 3 - step;
        var classes = field.Classes(family.Id).ToArray();
        Assert.NotEmpty(classes);
        foreach (var c in classes)
        {
            Assert.True((c.Scalar * (2 * period)).IsInteger);
            Assert.True(((c.Scalar * (6 * period) - 1) / period).IsInteger);
            Assert.Equal(c.Key, field.ReduceClass(c.Lift, c.Scalar, c.Torus).Key);
        }
    }

    [Fact]
    public void MarkedInputsAreImmutableAndValidatedBeforeSelection()
    {
        int[] parts = [2, 1];
        var p = new DeterminantPrimary(1, 0, parts);
        parts[1] = 2;
        Assert.Equal([2, 1], p.Partition);
        Assert.Throws<ArgumentException>(() => new DeterminantPrimary(1, 0, 1, 2));
        var field = Open(OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 2, 2, [1]), 3);
        var point = field.TorusPoint(1, [1]);
        Assert.Equal(new Rational(1, 4), Assert.Single(point));
        Assert.Throws<ArgumentException>(() => field.TorusPoint(1, []));
        Assert.Throws<ArgumentOutOfRangeException>(() => field.TorusPoint(2));
        Assert.Throws<ArgumentException>(() => field.ReduceClass([p], 0, [0]));
        Assert.Throws<ArgumentException>(() => field.ReduceCharacter(Blocks(0, 1), []));
        Assert.Throws<ArgumentException>(() => field.ReduceClass(Blocks(0, 1), new Rational(1, 4)));
        var c = field.ReduceClass(Blocks(0, 1), new Rational(1, 4), point);
        Assert.Throws<ArgumentException>(() => field.Character(c.Family.Id, c.Starts));
        Assert.Throws<ArgumentException>(() => field.Class(c.Family.Id, [1]));
        Assert.Throws<ArgumentException>(() => field.Class(c.Family.Id, c.Starts, [0]));
    }

    [Fact]
    public void SmithDigitsAndWeightsRemainExactBeyondTheCyclotomicRange()
    {
        var branches = OrdinaryCharacterSelector.TypeABranches(TypeAForm.Unitary, 1, 1, [0], [[-1]]);
        foreach (var q in new[] { (BigInteger.One << 61) - 1, BigInteger.One << 127 })
        {
            var field = Open(branches, q);
            Assert.Equal(q + 1, Assert.Single(field.CentralModuli));
            Assert.Equal(new Rational(q, q + 1), Assert.Single(field.TorusPoint(0, [q])));
            var row = field.ReduceCharacter([new(1, 0, 1)], [q * q]);
            Assert.Equal(BigInteger.One, Assert.Single(row.TorusWeight));
        }
    }
}
