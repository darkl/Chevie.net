using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SOEvenCharacterIndependentTests
{
    private sealed record Piece(string[] Coefficient, bool MinusOne);
    private sealed record Point(int FieldSize, Exact Value);
    private sealed record Seed(int Dimension, int Witt, int Index, Piece[] Terms, Point[] Values);
    private static readonly Seed[] Seeds = Read<Seed>("so-even-character-seeds.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Seeds.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void LocalizesTheOrderedRankOnePairWithItsNonzeroCuspidalGreenTrace(int index)
    {
        var s = Seeds[index];
        var row = new SOEvenCharacterCatalog(s.Dimension, s.Witt).Characters(s.Index, 1).Items[0];
        Assert.Equal(1, row.Positive!.Rank);
        Assert.Equal(1, row.Negative!.Rank);
        Assert.Equal(2, row.ComponentGroupOrder);
        Assert.Equal(2, row.ConnectedLabelStabilizerOrder);
        var uniform = Assert.Single(row.Expansion, t => !t.IsNonuniform);
        var correction = Assert.Single(row.Expansion, t => t.Defects.SequenceEqual(new[] { 2, 0 }));
        Assert.Single(row.Expansion, t => t.Defects.SequenceEqual(new[] { 0, 2 }));
        Assert.Equal(new[] { 2, 0 }, correction.Defects);
        Assert.True(correction.DefectQuadraticMinusOne);
        Assert.Empty(correction.Cycles);

        // The two-plane seed has one principal trace, equal to one on the regular
        // unipotent class. Its missing term is the generalized Green function
        // on the connected cuspidal SO4 support, with the local Witt sign.
        // The [0,2] column vanishes because the class has no negative space.
        var green = s.Witt == 1 ? GreenTable.SOPlus(4) : GreenTable.SOMinus(4);
        var i = Enumerable.Range(0, green.RowNames.Count).Single(i => green.RowNames[i] == "cuspidal");
        var j = Enumerable.Range(0, green.ColumnNames.Count).Single(j => green.ColumnNames[j] == "2,2(11)");
        var constant = new LaurentPolynomial([uniform.Coefficient]);
        var delta = correction.Coefficient * s.Witt * green[i, j];
        Assert.Equal(LaurentPolynomial.Variable * new Rational(row.Constituent == 0 ? s.Witt : -s.Witt, 2), delta);
        Assert.Equal(Polynomial(Assert.Single(s.Terms, t => !t.MinusOne).Coefficient), constant);
        Assert.Equal(Polynomial(Assert.Single(s.Terms, t => t.MinusOne).Coefficient), delta);
        Assert.False(delta.IsZero);
        foreach (var p in s.Values)
        {
            var sign = p.FieldSize % 4 == 1 ? 1 : -1;
            Cyclotomic value = constant.Evaluate(p.FieldSize) + sign * delta.Evaluate(p.FieldSize);
            Assert.Equal(p.Value.Number(), value);
            Assert.NotEqual<Cyclotomic>(constant.Evaluate(p.FieldSize), value);
        }
    }

    [Fact]
    public void ProductCharactersSeparateVeryEvenClassesInTheNativeD2Frame()
    {
        var rows = new SOEvenCharacterCatalog(4).Characters(limit: 100).Items
            .Where(r => r.Positive is { Rank: 2, IsDegenerate: true } && r.Negative == null).ToArray();
        Assert.Equal(2, rows.Length);
        var catalog = new SOEvenClassCatalog(4);
        var classes = new[] { catalog.ClassInfo([], new(2, 1, "11,2")), catalog.ClassInfo([], new(2, 1, "2,11")) };
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q, rows[0].Degree);
        Assert.Equal(q, rows[1].Degree);
        for (var r = 0; r < 2; r++)
        for (var c = 0; c < 2; c++)
        {
            var value = LaurentPolynomial.Zero;
            foreach (var t in rows[r].Expansion)
            {
                Assert.False(t.IsNonuniform);
                int[] word = t.Cycles.Count == 2
                    ? t.Cycles[0].Sign == 1 ? [] : [0, 1]
                    : t.ReverseOrthogonalFrame ^ rows[r].Orientation == SOOrientation.Odd ? [0] : [1];
                var names = Enumerable.Range(0, t.Cycles.Count).Select(i => "eta" + i).ToArray();
                value += t.Coefficient * catalog.Expression(word, classes[c], names).Terms
                    .Aggregate(LaurentPolynomial.Zero, (a, b) => a + b.Coefficient);
            }
            // St ⊗ 1 and 1 ⊗ St have value q on one product class and zero on the other.
            Assert.Equal(r == c ? q : LaurentPolynomial.Zero, value);
        }
    }

    [Fact]
    public void FreeOrbitCountsAndMarksStayExactAtSmallAndArbitraryPrecisionFields()
    {
        var catalog = new SOEvenCharacterCatalog(4);
        var row = catalog.Characters(limit: 100).Items.First(r => r.Orbits.Count == 2 && r.Orbits.All(o => o.Sign == 1));
        Assert.Equal((LaurentPolynomial.Variable + 1).Pow(2), row.Degree);
        Assert.Equal(BigInteger.Zero, catalog.Multiplicity(row.Id, 3));
        Assert.Equal(BigInteger.Zero, catalog.Multiplicity(row.Id, 5));
        Assert.Equal(BigInteger.One, catalog.Multiplicity(row.Id, 7));
        catalog.ValidateParameters(row.Id, 7, [1, 2]);
        row.ValidateOrbits(7, [new(1, 6), new(1, 3)]);
        var q = BigInteger.Pow(3, 101);
        var available = (q - 3) / 2;
        Assert.Equal(available * (available - 1) / 2, catalog.Multiplicity(row.Id, q));
        catalog.ValidateParameters(row.Id, q, [1, 2]);
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 7, [1, 5]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 7, [1, 3]));
        Assert.Throws<ArgumentException>(() => row.ValidateOrbits(7, [new(1, 8), new(1, 3)]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 7, [1]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id + "x", 7, [1, 2]));
        Assert.Throws<ArgumentException>(() => new SOEvenCharacterCatalog(4, -1).Multiplicity(row.Id, 7));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Multiplicity(row.Id, 4));
    }

    [Fact]
    public void ChecksNativeRowsPageReplayAndExpansionBudgets()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOEvenCharacterCatalog(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOEvenCharacterCatalog(5));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOEvenCharacterCatalog(4, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOEvenCharacterCatalog(4, maximumTerms: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOEvenFixedCharacter(1, 1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOEvenFixedCharacter(2, -1, 2));
        var a = new SOEvenCharacterCatalog(4).Characters(19, 2).Items;
        var b = new SOEvenCharacterCatalog(4).Characters(19, 1);
        Assert.Equal(20, b.NextOffset);
        Assert.Equal(a[0].Id, b.Items[0].Id);
        Assert.Same(a[0].Expansion, a[0].Expansion);
        Assert.True(a[0].Positive!.IsUniform);
        var limited = new SOEvenCharacterCatalog(4, maximumTerms: 1).Characters(19, 1).Items[0];
        Assert.Equal(a[0].Id, limited.Id);
        Assert.Throws<InvalidOperationException>(() => limited.Expansion);
    }
}
