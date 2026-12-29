using System.Numerics;

namespace Chevie.Tests;

public class OrthogonalClassViewTests
{
    [Theory]
    [InlineData(1, 3)]
    [InlineData(-1, 9)]
    public void FilteredPagesReplayInTheCompleteMarkedOrder(int witt, int q)
    {
        var selector = OrdinaryCharacterSelector.PGOEven(3, witt, q % 4);
        var full = selector.ClassCatalog();
        var filtered = selector.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1, semisimpleOnly: true);
        var expected = full.ClassTypes.Where(f =>
            f.Class.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
            f.Class.DeterminantSign == -1 && f.Class.Lift.IsSemisimple).ToArray();
        Assert.True(expected.Length > 1);
        Assert.Throws<ArgumentException>(() => filtered.Class(full.ClassTypes.First().Id));

        // Look up the last native ID before reading the first filtered page.
        Assert.Same(expected[^1], filtered.Class(expected[^1].Id));
        for (var i = 0; i < expected.Length; i++)
        {
            var page = filtered.Classes(offset: i, limit: 1);
            var family = Assert.Single(page.Items);
            Assert.Same(expected[i], family);
            Assert.Same(family, selector.Class(family.Id));
            Assert.Equal(i + 1 < expected.Length ? i + 1 : (int?)null, page.NextOffset);
        }

        var count = expected.Aggregate(BigInteger.Zero, (sum, f) => sum + f.Class.Multiplicity(q));
        Assert.Equal(count, filtered.ClassCount(q));
        Assert.Equal(expected.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Multiplicity),
            filtered.ClassCountFormula);
    }
}
