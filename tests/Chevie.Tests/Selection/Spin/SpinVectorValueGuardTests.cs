using System.Numerics;

namespace Chevie.Tests;

public class SpinVectorValueGuardTests
{
    [Fact]
    public void APositiveCoveringSignDoesNotIdentifyIndividualVectorRows()
    {
        var s = OrdinaryCharacterSelector.Spin(3, 1);
        var column = s.Classes.Families.First(c => c.Projection.Positive?.Partition is [1, 1, 1]);
        foreach (var kind in new[] { SpinCharacterKind.Paired, SpinCharacterKind.Faithful })
        {
            var row = s.Families.First(r => r.Sources[0].Kind == kind && r.Count(9) > 0);
            if (kind == SpinCharacterKind.Paired) Assert.Equal(1, row.CoveringSign);
            Assert.Throws<NotSupportedException>(() => s.Expression(row.Id, column.Id));
        }
    }

    [Fact]
    public void ConnectedChoicesAreCheckedAndRetainedOnReplay()
    {
        var s = OrdinaryCharacterSelector.Spin(5, 3, image: SpinImage.Omega);
        var row = s.Page(44, 1).Items.Single();
        var column = s.Classes.Page(70, 1).Items.Single();
        var first = s.Expression(row.Id, column.Id);
        Assert.Equal(["11,2", "2,11"], first.MinusOneChoices);
        var other = s.Representative(row.Id, column.Id, 3, minusOneLabel: "2,11");
        Assert.Equal("2,11", other.MinusOneLabel);
        Assert.Throws<ArgumentException>(() => first.Specialize(other));
        Assert.Throws<ArgumentException>(() => s.Expression(row.Id, column.Id, minusOneLabel: "11"));
        var replay = OrdinaryCharacterSelector.Spin(5, 3, image: SpinImage.Omega);
        Assert.Equal(first.Specialize(3).Value, replay.Specialize(other).Value);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.Spin(5, 3).Specialize(other));

        var even = OrdinaryCharacterSelector.Spin(4, 3);
        var id = even.Page(50, 1).Items.Single().Id;
        var c = even.Classes.Page(184, 1).Items.Single();
        Assert.Throws<ArgumentException>(() => even.Expression(id, c.Id, minusOneLabel: "2,11"));
        Assert.Throws<ArgumentException>(() => even.Expression(id, column.Id));
    }

    [Fact]
    public void ZeroSumsStillValidateTheFieldAndBothCanonicalStarts()
    {
        var s = OrdinaryCharacterSelector.Spin(3, 1);
        var row = s.Page(2, 1).Items.Single();
        var column = s.Classes.Page(6, 1).Items.Single();
        var e = s.Expression(row.Id, column.Id);
        Assert.Empty(e.Terms);
        Assert.Equal(Cyclotomic.Zero, e.Specialize(9, [1], [2]).Value);
        Assert.Throws<ArgumentException>(() => e.Specialize(9, [], [2]));
        Assert.Throws<ArgumentException>(() => e.Specialize(9, [2], [2]));
        Assert.Throws<ArgumentException>(() => e.Specialize(9, [1], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => e.Specialize(7, [1], [2]));
    }

    [Fact]
    public void ReplayOwnsItsMarksAndPagingNeverTruncatesTheExpansion()
    {
        var s = OrdinaryCharacterSelector.Spin(3, 1);
        var row = s.Page(3, 1).Items.Single();
        var c = s.Classes.Page(6, 1).Items.Single();
        BigInteger[] k = [1], x = [2];
        var point = s.Representative(row.Id, c.Id, 9, k, x);
        k[0] = x[0] = 0;
        Assert.Equal(BigInteger.One, Assert.Single(point.Character.Starts.Residues));
        Assert.Equal(new BigInteger(2), Assert.Single(point.Class.Vector.Starts!.Residues));
        var e = s.Expression(row.Id, c.Id);
        Assert.Throws<InvalidOperationException>(() => s.ExpressionPage(row.Id, c.Id, limit: 1, maximumTerms: 1));
        Assert.Same(e, s.Expression(row.Id, c.Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => s.ExpressionPage(row.Id, c.Id, offset: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => s.ExpressionPage(row.Id, c.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => s.Expression(row.Id, c.Id, maximumTerms: 0));
        Assert.Empty(s.ExpressionPage(row.Id, c.Id, offset: 2).Terms.Items);
        Assert.Throws<ArgumentException>(() => s.Expression(row.Id + "x", c.Id));
        Assert.Throws<ArgumentException>(() => s.Expression(row.Id, c.Id + "x"));
        Assert.Throws<ArgumentException>(() => s.Expression(row.Id, s.Classes.Page(7, 1).Items.Single().Id).Specialize(point));
    }
}
