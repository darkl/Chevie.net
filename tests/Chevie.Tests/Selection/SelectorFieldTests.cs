using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SelectorFieldTests
{
    private sealed record Profile(string Kind, int Dimension, string Label, string[] Polynomial,
        string[] Fields, string[] Values);

    private static readonly Profile[] Profiles = Read<Profile>("linear-counts.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Profiles.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void BothSidesMatchTheExactPolynomialAndItsRealizableCounts(int index)
    {
        var sample = Profiles[index];
        if (sample.Kind == "gl") Check(OrdinaryCharacterSelector.GL(sample.Dimension));
        else Check(OrdinaryCharacterSelector.GU(sample.Dimension));

        void Check<TFactor, TClass, TExpression>(LinearCharacterSelector<TFactor, TClass, TExpression> picker)
        {
            var row = picker.Characters().Items.Single(c => c.Label == sample.Label);
            var column = picker.Classes().Items.Single(c => c.Label == sample.Label);
            Assert.Equal(Polynomial(sample.Polynomial), row.Multiplicity);
            Assert.Equal(row.Multiplicity, column.Multiplicity);
            for (var i = 0; i < sample.Fields.Length; i++)
            {
                var q = BigInteger.Parse(sample.Fields[i]);
                var expected = BigInteger.Parse(sample.Values[i]);
                Assert.Equal(expected, picker.Multiplicity(row.Id, q));
                Assert.Equal(expected, picker.Multiplicity(column.Id, q));
            }
        }
    }

    [Fact]
    public void FieldCountsDoNotConstructRootsOfUnityOrRequireARepresentableCharacteristic()
    {
        var picker = OrdinaryCharacterSelector.GL(2);
        var p = (BigInteger.One << 61) - 1;
        var row = picker.Characters().Items[0];
        var scalar = picker.Classes().Items.Single(c => c.Label == "1:[1,1]");
        var expression = picker.Expression(row.Id, scalar.Id);
        Assert.Equal((p - 1) * (p - 2) / 2, picker.Multiplicity(row.Id, p));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.Specialize(p, [0], [0, 1]));
        foreach (var q in new[] { p, p * p, BigInteger.One << 1024 })
        {
            var rows = picker.Characters().Items;
            Assert.Equal(q * q - 1, rows.Aggregate(BigInteger.Zero, (sum, r) => sum + picker.Multiplicity(r.Id, q)));
        }
    }

    [Fact]
    public void RejectsInvalidSizesBeforeTestingCapacity()
    {
        var picker = OrdinaryCharacterSelector.GL(8);
        var id = picker.Characters(limit: 1).Items[0].Id;
        Assert.Equal(BigInteger.Zero, picker.Multiplicity(id, 2));
        BigInteger[] invalid = [-1, 0, 1, 6, 341550071728321, BigInteger.Pow(101 * 103, 12),
            BigInteger.Pow(65537, 7) * 103, BigInteger.Parse("318665857834031151167461")];
        foreach (var q in invalid)
            Assert.Throws<ArgumentOutOfRangeException>(() => picker.Multiplicity(id, q));
    }
}
