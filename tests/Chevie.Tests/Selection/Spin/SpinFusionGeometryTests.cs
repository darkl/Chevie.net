using System.Numerics;

namespace Chevie.Tests;

public class SpinFusionGeometryTests
{
    [Fact]
    public void SplitFourSpaceHasTheClassSizesOfTheTwoSpecialLinearFactors()
    {
        // Spin4+(3) = SL2(3) × SL2(3). The vector kernel changes both
        // signs, while the full center can change each independently.
        var sl = Sl2Classes();
        Assert.Equal(7, sl.Count);
        foreach (var target in new[] { SpinImage.Spin, SpinImage.Omega, SpinImage.ProjectiveOmega })
        {
            var signChanges = target switch
            {
                SpinImage.Spin => new[] { (1, 1) },
                SpinImage.Omega => [(1, 1), (-1, -1)],
                _ => [(1, 1), (-1, -1), (1, -1), (-1, 1)]
            };
            var expected = new List<int>();
            var seen = new HashSet<(int, int)>();
            foreach (var (a, first) in sl)
            foreach (var (b, second) in sl)
            {
                if (seen.Contains((a, b))) continue;
                var orbit = signChanges.Select(pair =>
                    (pair.Item1 == 1 ? a : first.Negative, pair.Item2 == 1 ? b : second.Negative)).ToHashSet();
                seen.UnionWith(orbit);
                expected.Add(orbit.Count * first.Size * second.Size / signChanges.Length);
            }
            var catalog = new SpinClassCatalog(4, 3, image: target);
            var sizes = catalog.Families.SelectMany(f => Enumerable.Repeat(
                (int)f.ClassSize.Evaluate(3).Numerator, (int)f.Count(3)));
            Assert.Equal(expected.Order(), sizes.Order());
            Assert.Equal(new Rational(expected.Sum()), catalog.GroupOrder.Evaluate(3));
            Assert.Equal(new Rational(expected.Count), catalog.ClassNumber.Evaluate(3));
        }
    }

    // Encode a matrix by its four ternary digits. Enumerate conjugates
    // directly in the order-24 group, independent of the projection formulas.
    private static Dictionary<int, (int Negative, int Size)> Sl2Classes()
    {
        static int Pack(int a, int b, int c, int d) => a % 3 + 3 * (b % 3) + 9 * (c % 3) + 27 * (d % 3);
        var k = Enumerable.Range(0, 3).ToArray();
        var group = (from a in k from b in k from c in k from d in k
                     where (a * d - b * c + 6) % 3 == 1
                     select (a, b, c, d)).ToArray();
        Assert.Equal(24, group.Length);
        var labels = new Dictionary<int, int>();
        foreach (var (a, b, c, d) in group)
        {
            var x = Pack(a, b, c, d);
            if (labels.ContainsKey(x)) continue;
            foreach (var (u, v, w, z) in group)
            {
                var l = u * a + v * c;
                var m = u * b + v * d;
                var r = w * a + z * c;
                var s = w * b + z * d;
                labels[Pack(l * z + m * (3 - w), l * (3 - v) + m * u,
                    r * z + s * (3 - w), r * (3 - v) + s * u)] = x;
            }
        }
        return group.Select(x => (Id: Pack(x.a, x.b, x.c, x.d), Neg: Pack(3 - x.a, 3 - x.b, 3 - x.c, 3 - x.d)))
            .Where(e => labels[e.Id] == e.Id)
            .ToDictionary(e => e.Id, e => (labels[e.Neg], labels.Values.Count(y => y == e.Id)));
    }

    [Theory]
    [InlineData(3, 1, 9, SpinImage.ProjectiveOmega, 360, 7)]
    [InlineData(4, -1, 3, SpinImage.Spin, 720, 13)]
    [InlineData(4, -1, 3, SpinImage.Omega, 360, 7)]
    [InlineData(4, 1, 3, SpinImage.ProjectiveOmega, 144, 16)]
    [InlineData(4, 1, 3, SpinImage.Spin, 576, 49)]
    public void StreamedClassesExhaustSmallImagesAndReplayInTheirOwnFrame(
        int dimension, int witt, int q, SpinImage image, int order, int count)
    {
        // Spin4−(3) and Spin3(9) are SL2(9), with projective image A6.
        var catalog = new SpinClassCatalog(dimension, q % 8, witt, image);
        var replay = new SpinClassCatalog(dimension, q % 8, witt, image);
        var keys = new HashSet<(string Id, string Residues)>();
        var size = BigInteger.Zero;
        foreach (var x in catalog.Classes(q))
        {
            var starts = x.Vector.Starts!;
            Assert.True(keys.Add((x.Family.Id, string.Join(",", starts.Residues))));
            var y = replay.Family(x.Family.Id).Representative(q, starts.Residues);
            Assert.Equal((x.Lift, x.Spinor, x.Vector.Projection.Orientation),
                (y.Lift, y.Spinor, y.Vector.Projection.Orientation));
            Assert.Equal(x.Vector.LinearOrbits, y.Vector.LinearOrbits);
            Assert.Equal(new BigInteger(order), x.CentralizerOrder * x.ClassSize);
            size += x.ClassSize;
        }
        Assert.Equal(count, keys.Count);
        Assert.Equal(new BigInteger(order), size);
    }

    [Fact]
    public void TheOrderFourCenterAndTheHalfSpinLatticesUseDifferentKernels()
    {
        // CTblLib 1.3.11, 4.U4(3) regular classes and O8+(3) identity.
        var vector = new SpinVectorClass(3, [new SpinFixedPrimary(1, [5, 1], [1, 1])]);
        var f = new SpinClassFusion(vector);
        var b = f.Branches.Single();
        Assert.Equal(8, b.SpinClasses.Count);
        Assert.Equal(new Rational(108), b.Spin.CentralizerOrder.Evaluate(3));
        Assert.Equal(new Rational(27), b.ProjectiveOmega.CentralizerOrder.Evaluate(3));
        Assert.Equal([0, 1, 4, 5], b.ProjectiveOmega.Orbits[0]);
        Assert.Equal([2, 3, 6, 7], b.ProjectiveOmega.Orbits[1]);
        Assert.Empty(b.HalfSpin);
        var identity = new SpinVectorClass(3, [new SpinFixedPrimary(1, [1, 1, 1, 1, 1, 1, 1, 1], [1])]);
        var d4 = new SpinClassFusion(identity).Branches.Single();
        Assert.Equal(new Rational(4_952_179_814_400), d4.ProjectiveOmega.CentralizerOrder.Evaluate(3));
        Assert.All(d4.HalfSpin, h => Assert.Equal(2 * d4.ProjectiveOmega.CentralizerOrder, h.CentralizerOrder));
        Assert.Equal([0, 1], d4.HalfSpin.Select(h => h.VolumeIndex!.Value));
        var d6 = new SpinVectorClass(3, [new SpinFreePrimary(1, 1, 1, 6)], SOOrientation.Even);
        Assert.Equal([1, 0], new SpinClassFusion(d6).Branches.Single().HalfSpin.Select(h => h.VolumeIndex!.Value));
    }

    [Fact]
    public void ANameBindsBothSignedStartsAtArbitraryPrecision()
    {
        var q = BigInteger.Pow(3, 100);
        var orbit = new SpinFreePrimary(1, 1, -1, 2);
        var v = new SpinVectorClass(1, [orbit, orbit], SOOrientation.Even);
        var names = new[] { ("a", false), ("a", true) };
        var f = new SpinClassFusion(v, freeParameters: names);
        names[1] = ("b", false);
        Assert.True(f.Matches[0].Single().Forced);
        var phase = new Rational(1, q - 1);
        var point = f.Specialize(q, new Dictionary<string, Rational> { ["a"] = phase });
        Assert.Equal(SpinNegationKind.Fixed, point.Branch.Kind);
        Assert.Equal(phase + new Rational(1, 2), point.Opposite!.FreePhases[0]);
        Assert.Equal(phase, point.Opposite.FreePhases[1]);
        Assert.Equal(new Rational(q + 4), new SpinClassCatalog(3, 1).ClassNumber.Evaluate(q));
    }

    [Fact]
    public void VolumeSquaresAndLiftConversionHaveTheRankParity()
    {
        // The Clifford volume in 2n dimensions squares to (−1)^n.
        // Reducing an opposite pair of logarithms contributes one full turn.
        foreach (var n in new[] { 2, 3, 4, 5, 6 })
        {
            var v = new SpinVectorClass(1, [new SpinFreePrimary(1, 1, 1, n)], SOOrientation.Odd);
            var f = new SpinClassFusion(v, new(-1, -1));
            var m = new SpinFusionMarks(0, 1, 1);
            var next = f.Translate(m, SpinCentralElement.V0);
            var back = f.Translate(next, SpinCentralElement.V0);
            var parity = n % 2 == 0 ? 1 : -1;
            Assert.Equal(new SpinFusionMarks(0, 1, parity), back);
            var original = f.Specialize(17, new Dictionary<string, Rational> { ["x1"] = new(5, 8) });
            var second = new SpinClassFusion(f.Opposite!).Specialize(17,
                new Dictionary<string, Rational> { ["x1"] = original.Opposite!.FreePhases[0] });
            Assert.Equal(parity, original.OppositeLiftSign * second.OppositeLiftSign);
            Assert.Equal(new Rational(5, 8), second.Opposite!.FreePhases.Single());
        }
    }

    [Fact]
    public void TheTwoHalfSpinObstructionsHaveDifferentRoles()
    {
        var block = new SpinFixedPrimary(1, [3, 1], [1, 1]);
        var other = new SpinFixedPrimary(-1, [3, 1], [-1, -1]);
        var fusion = new SpinClassFusion(new SpinVectorClass(3, [block, other]), new(-1, 1));
        var branch = fusion.Branches.Single();
        foreach (var volume in new[] { 0, 1 })
        foreach (var kernel in new[] { 0, 1 })
        {
            var original = new SpinFusionMarks(0, 1, 1, new(volume, kernel));
            var next = fusion.Translate(original, SpinCentralElement.V1);
            Assert.Equal(new SpinFusionMarks(1, -1, -1, original.Obstruction), next);
            Assert.Equal(original, fusion.Translate(next, SpinCentralElement.V1));
            if (volume == 1) Assert.Throws<ArgumentException>(() => branch.ClassIndex(next));
            else Assert.Equal(2, branch.ClassIndex(next));
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => new HalfSpinObstruction(1, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new HalfSpinObstruction(2, 0));
    }

    [Fact]
    public void RejectWrongImageFrameAndAmbiguousStarts()
    {
        var v = new SpinVectorClass(3, [new SpinFixedPrimary(1, [3], [1])]);
        var f = new SpinClassFusion(v);
        var b = f.Branches.Single();
        Assert.Throws<ArgumentException>(() => new SpinClassFusion(v, new(1, 1)));
        Assert.Throws<ArgumentException>(() => f.Translate(new(0, 1, 1), SpinCentralElement.V1));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.Translate(new(0, 1, 1), (SpinCentralElement)42));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinFusionMarks(2, 1, 1));
        Assert.Throws<ArgumentException>(() => b.ClassIndex(new(1, 1, 1)));
        Assert.Throws<ArgumentException>(() => b.ClassIndex(new(0, 1, 1, new(0, 0))));
        Assert.Throws<ArgumentOutOfRangeException>(() => b.ClassIndex(default));
        var small = f.Specialize(3, new Dictionary<string, Rational>());
        Assert.Null(small.Opposite);
        Assert.Null(small.OppositeLiftSign);
        Assert.Throws<ArgumentException>(() => f.Specialize(3, new Dictionary<string, Rational> { ["x"] = 0 }));
        var outside = new SpinVectorClass(1, [new SpinFixedPrimary(-1, [3, 1], [1, -1])]);
        Assert.Throws<InvalidOperationException>(() => new SpinClassFusion(outside));
        Assert.Throws<ArgumentException>(() => b.Quotient(SpinImage.HalfSpinImage0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpinClassCatalog(4, 1, image: (SpinImage)99));
        var x = new SpinFreePrimary(1, 1, -1, 1);
        var v2 = new SpinVectorClass(1, [x, x], SOOrientation.Even);
        Assert.Throws<ArgumentException>(() => new SpinClassFusion(v2, freeParameters: [("a", false), ("a", false)]));
        Assert.Throws<ArgumentException>(() => new SpinClassFusion(v2, freeParameters: []));
        var pair = new SpinClassFusion(v2);
        Assert.Throws<ArgumentException>(() => pair.Specialize(9, new Dictionary<string, Rational> { ["x1"] = new(1, 8) }));
        var values = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(7, 8) };
        Assert.Throws<ArgumentException>(() => pair.Specialize(9, values));
        values["x2"] = new(1, 4);
        Assert.Throws<ArgumentException>(() => pair.Specialize(9, values));
        Assert.Throws<ArgumentOutOfRangeException>(() => pair.Specialize(3, values));
        Assert.Throws<ArgumentException>(() => new SpinClassCatalog(4, 3, image: SpinImage.HalfSpinImage0));
        Assert.Throws<ArgumentException>(() => new SpinClassCatalog(8, 3, -1, SpinImage.HalfSpinImage1));
        Assert.Throws<ArgumentException>(() => new SpinClassCatalog(10, 1, image: SpinImage.HalfSpinImage1));
        var id = new SpinClassCatalog(8, 3, image: SpinImage.HalfSpinImage0).Page(limit: 1).Items[0].Id;
        Assert.Throws<ArgumentException>(() => new SpinClassCatalog(8, 3, image: SpinImage.HalfSpinImage1).Family(id));
        Assert.Throws<ArgumentException>(() => new SpinClassCatalog(8, 3, image: SpinImage.Omega).Family(id));
        var catalog = new SpinClassCatalog(8, 3, image: SpinImage.HalfSpinImage0);
        Assert.Throws<ArgumentException>(() => catalog.Family(id.Replace("half-spin-image", "half-spin")));
        Assert.Throws<ArgumentException>(() => catalog.Family(id + "x"));
        Assert.Throws<ArgumentException>(() => catalog.Family(id).Representative(3, [BigInteger.One]));
    }
}
