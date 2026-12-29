using System.Numerics;

namespace Chevie.Tests;

public class SpinProjectionGuardTests
{
    [Theory]
    [InlineData(3)]
    [InlineData(9)]
    public void FourSpaceRegularClassesHaveTheExpectedCentralizers(int q)
    {
        // Spin4+ is SL2(q) × SL2(q), Spin4− is SL2(q²). A regular
        // unipotent centralizer in SL2 over a field of size Q has order 2Q.
        foreach (var witt in new[] { 1, -1 })
        {
            var v = new SpinVectorClass(q % 8, [new SpinFixedPrimary(1, [3, 1], [1, witt])]);
            Assert.Equal(witt, v.WittSign);
            var f = v.LiftFiber();
            var size = witt == 1 ? 4 : 2;
            Assert.Equal(size, f.Representatives.Count);
            Assert.Equal(new Rational(size * q * q), f.CentralizerOrder.Evaluate(q));
            Assert.Equal(size / 2, f.OmegaClassCount);
        }
    }

    [Fact]
    public void SimultaneousChangesCanPreserveTheLiftWhenNeitherSignAloneDoes()
    {
        var plus = new SpinFixedPrimary(1, [3, 1], [1, 1]);
        var minus = new SpinFixedPrimary(-1, [3, 1], [-1, -1]);
        var f = new SpinVectorClass(3, [plus, minus]).LiftFiber();
        Assert.Equal([0, 1, 1, 0], new[] { new SpinClassMarks(1, 1), new(1, -1), new(-1, 1), new(-1, -1) }
            .Select(f.ClassIndex));
        Assert.Equal(1, f.OmegaClassCount);
        Assert.Throws<ArgumentOutOfRangeException>(() => f.ClassIndex(default));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.ClassIndex(new(1, 0)));
    }

    [Fact]
    public void FramesAndCayleySignsAreExplicitAndImmutable()
    {
        var partition = new[] { 5, 1 };
        var signs = new[] { 1, 1 };
        var block = new SpinFixedPrimary(1, partition, signs);
        var blocks = new SpinVectorPrimary[] { block };
        var projection = new SpinVectorClass(3, blocks);
        partition[0] = 1;
        signs[1] = -1;
        blocks[0] = new SpinFixedPrimary(1, [1], [1]);
        Assert.Equal([5, 1], projection.Primary.Single().Partition);
        Assert.Equal([1, 1], block.Signs);
        Assert.Equal(-1, projection.WittSign);
        Assert.Equal(new Rational(108), projection.LiftFiber().CentralizerOrder.Evaluate(3));
        Assert.Throws<ArgumentException>(() => new SpinVectorClass(3, [block], SOOrientation.Odd));
        Assert.Throws<ArgumentException>(() => new SpinVectorClass(3, [block, block]));
        Assert.Throws<ArgumentException>(() => new SpinFixedPrimary(1, [3, 1], [1]));
        Assert.Throws<ArgumentException>(() => new SpinFixedPrimary(1, [1, 1], [1, 1]));
        Assert.Throws<ArgumentException>(() => new SpinFixedPrimary(1, [2, 1], [1]));
        Assert.Throws<ArgumentException>(() => new SpinFixedPrimary(1, [1, 3], [1, 1]));
        Assert.Throws<ArgumentException>(() => new SpinFixedPrimary(-1, [3], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinFixedPrimary(1, [3], [0]));
        Assert.Throws<ArgumentException>(() => new SpinVectorClass(3, [new SpinFixedPrimary(1, [1], [1])]));
        var even = new SpinFixedPrimary(1, [2, 2], []);
        Assert.Throws<ArgumentException>(() => new SpinVectorClass(3, [even]));
        foreach (var frame in new[] { SOOrientation.Even, SOOrientation.Odd })
            Assert.Equal(frame, new SpinVectorClass(3, [even], frame).LiftFiber().Projection.Orientation);
    }

    [Fact]
    public void AFreePrimaryRequiresItsOwnFullReturnAndDeclaredQuadraticMark()
    {
        var free = new SpinFreePrimary(1, 1, -1, [2]);
        var v = new SpinVectorClass(1, [free], SOOrientation.Odd);
        var phases = new[] { new Rational(-7, 8) };
        var point = v.Specialize(9, phases);
        phases[0] = 0;
        Assert.Equal(new Rational(1, 8), point.FreePhases.Single());
        Assert.Equal(4, v.LiftFiber().Representatives.Count);
        Assert.Throws<ArgumentException>(() => v.Specialize(9, [new(1, 4)]));
        Assert.Throws<ArgumentException>(() => v.Specialize(9, [new(1, 10)]));
        Assert.Throws<ArgumentException>(() => v.Specialize(9, [0]));
        Assert.Throws<ArgumentException>(() => v.Specialize(9, []));
        Assert.Throws<ArgumentOutOfRangeException>(() => v.Specialize(3, [new(1, 8)]));
        Assert.Throws<ArgumentException>(() => new SpinFreePrimary(1, 1, 1, [1, 2]));
        var repeated = new SpinVectorClass(1, [free, free], SOOrientation.Even);
        Assert.Throws<ArgumentException>(() => repeated.Specialize(9, [new(1, 8), new(7, 8)]));
        var outside = new SpinVectorClass(1, [new SpinFixedPrimary(-1, [3, 1], [1, -1])]);
        Assert.Equal(-1, outside.SpinorNorm);
        Assert.Throws<InvalidOperationException>(() => outside.LiftFiber());
    }

    [Fact]
    public void ProjectionReplayKeepsNormScopeAndCanonicalVolumeComparison()
    {
        var first = new SpinProjectionCatalog(3, 1).Families.First();
        Assert.Equal("spin-projections/v1/3/1/1/spin/0/i%5B1%5D%201%3A%5B1%5D%281%29%20unique/" +
            "spin-orbits/v1/1/1/vector/1/0/i1:", first.Id);
        var selected = new SpinProjectionCatalog(4, 1);
        var allKernel = new SpinProjectionCatalog(4, 1, spinorNorm: 1);
        var other = new SpinProjectionCatalog(4, 1, spinorNorm: -1);
        Assert.True(allKernel.Families.Count() > selected.Families.Count());
        Assert.Contains(selected.Families, f => f.ReversalResidue.HasValue);
        Assert.All(allKernel.Families, f => Assert.Null(f.ReversalResidue));
        var page = selected.Page(limit: 4);
        Assert.Equal(4, page.NextOffset);
        var family = selected.Page(4, 1).Items.Single();
        Assert.Equal(family.Id, new SpinProjectionCatalog(4, 1).Family(family.Id).Id);
        foreach (var wrong in new[] { allKernel, other, new SpinProjectionCatalog(4, 1, -1),
            new SpinProjectionCatalog(4, 5), new SpinProjectionCatalog(5, 1) })
            Assert.Throws<ArgumentException>(() => wrong.Family(family.Id));
        Assert.Throws<ArgumentException>(() => selected.Family(family.Id + "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinProjectionCatalog(3, 1, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinProjectionCatalog(2, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinProjectionCatalog(4, 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinProjectionCatalog(4, 1, spinorNorm: 0));
        var mixed = allKernel.Families.First(f => f.Orbits.Coordinates.Count > 0 && f.Orbits.Count(9) > 0);
        var digits = mixed.Orbits.Representatives(9).First().Residues.ToArray();
        var point = mixed.Representative(9, digits);
        digits[0] = BigInteger.MinusOne;
        Assert.True(point.Starts!.Residues[0].Sign >= 0);
        Assert.Throws<ArgumentException>(() => mixed.Representative(9, digits));
    }
}
