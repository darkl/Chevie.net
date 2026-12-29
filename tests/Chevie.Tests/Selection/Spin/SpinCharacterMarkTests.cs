using System.Numerics;

namespace Chevie.Tests;

public class SpinCharacterMarkTests
{
    [Fact]
    public void ComplementaryFaithfulFramesSelectOneSourcePerTuple()
    {
        var catalog = new SpinCharacterCatalog(8, 1, image: SpinImage.HalfSpinImage1);
        var f = catalog.Families.First(x => x.Sources.Count == 2 && x.Sources[0].Exceptional.SequenceEqual([1, 1])
            && x.Orbits.Coordinates is [{ Pool: { Degree: 2, Sign: 1 }, First: [1] }]);
        Assert.Equal(new int?[] { 1, -1 }, f.Sources.Select(s => s.Orientation));
        var starts = new BigInteger[] { 2 };
        var a = f.Representative(9, starts);
        starts[0] = 3;
        var b = f.Representative(9, starts);
        Assert.Equal(new BigInteger(2), a.Starts.Residues[0]);
        Assert.Same(f.Sources[1], a.Source);
        Assert.Same(f.Sources[0], b.Source);
        Assert.Equal(new[] { -Cyclotomic.One, Cyclotomic.One }, a.Volumes);
        Assert.Equal(a.Volumes, b.Volumes);
        Assert.Equal(f.Count(9), new BigInteger(f.Orbits.Representatives(9).Count()));
        Assert.Throws<ArgumentException>(() => f.Sources[0].Specialize(9, [2]));
        Assert.Throws<ArgumentException>(() => f.Sources[1].Specialize(9, [3]));
        Assert.False(a.Source.Descent(SpinImage.Omega).Allowed);
        Assert.False(a.Source.Descent(SpinImage.ProjectiveOmega).Allowed);
        Assert.Equal(0, a.Source.Descent(SpinImage.HalfSpinImage1).Congruence!.Exponent([2]));
        Assert.Equal(2, a.Source.Descent(SpinImage.HalfSpinImage0).Congruence!.Exponent([2]));
        Assert.Throws<NotSupportedException>(() => ((IList<BigInteger>)a.Starts.Residues)[0] = 7);
    }

    [Fact]
    public void ProjectiveDescentRefinesQuadraticPoolsBeforeCounting()
    {
        var q = LaurentPolynomial.Variable;
        var catalog = new SpinCharacterCatalog(8, 1, image: SpinImage.ProjectiveOmega);
        var source = catalog.Spectra.First(s => s.Kind == SpinCharacterKind.Vector &&
            s.Orbits.Coordinates is [{ Pool: { Degree: 4, Sign: 1 } }]);
        Assert.Equal((q.Pow(4) - 4 * q.Pow(2) + 3) * new Rational(1, 16), source.Orbits.Multiplicity);
        Assert.Equal(new[] { 2 }, source.Eligibility!.Weights);
        Assert.Throws<ArgumentException>(() => source.Specialize(9, [1]));
        Assert.True(Assert.Single(source.Specialize(9, [2])).ProjectiveOmega);
        var f = catalog.Families.First(x => x.Orbits.Coordinates is [{ Pool: { Degree: 4, Sign: 1 } }]);
        Assert.False(f.Orbits.Catalog.IsVector);
        Assert.True(f.Orbits.Catalog.HasQuadraticMarks);
        Assert.Equal("k1", f.Orbits.Coordinates[0].Name);
        Assert.Same(f.Orbits, f.Orbits.Catalog.Family(f.Orbits.Id));
        Assert.Equal(1, f.Orbits.Coordinates[0].Pool.QuadraticSign);
        Assert.True(f.Count(9) < source.Orbits.Count(9));
        Assert.Throws<ArgumentException>(() => f.Representative(9, [1]));
        Assert.True(f.Representative(9, [2]).ProjectiveOmega);
    }

    [Fact]
    public void MarkingAnUnequalReturnChangesThePullbackWithoutRelabelingRows()
    {
        var catalog = new SpinCharacterCatalog(8, 3, image: SpinImage.HalfSpinImage0);
        var s = catalog.Spectra.First(s => s.OrderedCocycle != null && s.Orbits.Coordinates.Count == 0);
        Assert.Null(s.DiagonalOrbits);
        var packet = s.Specialize(3);
        Assert.Equal(new[] { 0, 1, 2, 3 }, packet.Select(r => r.Member));
        Assert.Equal(new int?[] { 0, 0, 1, 1 }, s.Members.Select(m => m.Pair));
        Assert.Equal(new int?[] { 1, -1, 1, -1 }, s.Members.Select(m => m.Spinor));
        Assert.Null(Assert.Single(packet[0].HalfSpin).Orbits);
        var a = s.Specialize(3, diagonalCocycle: 0)[0];
        var b = s.Specialize(3, diagonalCocycle: 1)[0];
        Assert.Equal(a.Volumes, b.Volumes);
        Assert.Equal(a.VolumeActions![0], b.VolumeActions![1]);
        Assert.Equal(5, a.VolumeActions[0][0] + b.VolumeActions[0][0]);
        Assert.Throws<ArgumentException>(() => s.Specialize(3, diagonalCocycle: 2));
        var ordinary = catalog.Spectra.First(x => x.OrderedCocycle == null && x.Orbits.Coordinates.Count == 0);
        Assert.Throws<ArgumentException>(() => ordinary.Specialize(3, diagonalCocycle: 0));
    }

    [Fact]
    public void RepeatedSlotsUseIncreasingStartsAndArbitraryPrecisionCounts()
    {
        var catalog = new SpinCharacterCatalog(5, 1);
        var f = catalog.Families.First(x => x.CoveringSign == 1 &&
            x.Orbits.Capacities is [{ Pool.Sign: 1, Required: 2 }] &&
            x.Orbits.Coordinates.All(c => c.First.Count == 1));
        var q = LaurentPolynomial.Variable;
        Assert.Equal((q - 5) * (q - 9) * new Rational(1, 32), f.Multiplicity);
        Assert.Equal((q + 1).Pow(2) * (q.Pow(2) + 1), f.Degree);
        var field = BigInteger.Pow(3, 64);
        Assert.Equal((field - 5) * (field - 9) / 32, f.Count(field));
        Assert.Equal(BigInteger.Zero, f.Count(9));
        Assert.Equal(new BigInteger[] { 1, 2 }, f.Representative(17, [1, 2]).Exponents);
        Assert.Throws<ArgumentException>(() => f.Representative(9, [1, 1]));
        Assert.Throws<ArgumentException>(() => f.Representative(17, [2, 1]));
        Assert.Throws<ArgumentException>(() => f.Representative(17, [1, 4]));
        Assert.Throws<ArgumentException>(() => f.Representative(17, [1]));
    }

    [Fact]
    public void MixedExchangedUnitaryReturnKeepsTheMultiplierOffset()
    {
        var catalog = new SpinCharacterCatalog(8, 1);
        var s = catalog.Spectra.First(s => s.Kind == SpinCharacterKind.Faithful && s.Orientation == 1 &&
            s.Orbits.Coordinates is [{ Pool: { Degree: 1, Sign: 1, Exchanged: false }, First: [2] },
                { Pool: { Degree: 1, Sign: -1, Exchanged: true } }]);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q - 1, s.Weights[1].Slope);
        Assert.Equal((q + 1) * new Rational(1, 2), s.Weights[1].Offset);
        var row = Assert.Single(s.Specialize(9, [0, 1]));
        Assert.Equal(new Rational(1, 8), row.Starts.Multiplier);
        Assert.Equal(new[] { Rational.Zero, new Rational(13, 80) }, row.Phases);
        Assert.Equal(-Cyclotomic.One, row.Volumes[0]);
    }

    [Fact]
    public void ReplayChecksTheWholeScopeAndPreservesLatticeOrder()
    {
        var catalog = new SpinCharacterCatalog(12, 1, image: SpinImage.HalfSpinImage0);
        var f = catalog.Page(limit: 1).Items.Single();
        var replay = new SpinCharacterCatalog(12, 1, image: SpinImage.HalfSpinImage0);
        Assert.Equal(f.Label, replay.Family(f.Id).Label);
        Assert.Equal(SpinCentralElement.V1, catalog.Classes.Kernel[1]);
        Assert.Throws<ArgumentException>(() => new SpinCharacterCatalog(12, 1, image: SpinImage.HalfSpinImage1).Family(f.Id));
        Assert.Throws<ArgumentException>(() => catalog.Family(f.Id + "x"));
        Assert.Throws<ArgumentException>(() => catalog.Family(catalog.Classes.Families.First().Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Rows(3).First());
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinCharacterCatalog(5, 1, -1));
        Assert.Throws<ArgumentException>(() => new SpinCharacterCatalog(8, 1, -1, SpinImage.HalfSpinImage0));
        Assert.Throws<ArgumentException>(() => new SpinCharacterCatalog(4, 1, 1, SpinImage.HalfSpinImage1));
    }
}
