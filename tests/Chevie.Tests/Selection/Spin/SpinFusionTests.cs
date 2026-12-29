using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpinFusionTests
{
    private sealed record Mark(int Side, int Spinor, int Lift)
    {
        internal SpinFusionMarks Value => new(Side, Spinor, Lift);
    }
    private sealed record Block(int? Eigenvalue, int[] Partition, int[]? Signs, int Degree, int Sign,
        int Quadratic, string? Name, bool Negated)
    {
        internal SpinVectorPrimary Primary => Eigenvalue is int value
            ? new SpinFixedPrimary(value, Partition, Signs!)
            : new SpinFreePrimary(Degree, Sign, Quadratic, Partition);
    }
    private sealed record Power(string? Name, bool Negated, int Frobenius, string Exponent);
    private sealed record Test(int Target, int Power, bool Inverse, int Reversals);
    private sealed record Image(string[] Kernel, string[] Stabilizer, int[][] Orbits, string[] Order,
        int? Quotient, int? VolumeIndex);
    private sealed record Branch(string Kind, int[] Residues, Mark[] Classes, int[] Indices, Image[] Images);
    private sealed record Point(int Q, Dictionary<string, string> Values, int Branch, int? Sign);
    private sealed record Profile(int Residue, Block[] Blocks, string Orientation, Mark? Comparison,
        Mark[][] Translations, Branch[] Branches, Point[] Points, int[]? Opposite, int? Sign, Power[]? Powers,
        Test[][] Matches);
    private sealed record Fixture(string Revision, Profile[] Data);
    private static readonly Fixture Oracle = Read<Fixture>("spin-fusion.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Data.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeMarksTransportAndExactImageOrders(int index)
    {
        Assert.Equal("4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7", Oracle.Revision);
        var p = Oracle.Data[index];
        var v = new SpinVectorClass(p.Residue, p.Blocks.Select(b => b.Primary).ToArray(),
            Enum.Parse<SOOrientation>(p.Orientation, true));
        var parameters = p.Blocks.Where(b => b.Name != null).Select(b => (b.Name!, b.Negated)).ToArray();
        var fusion = new SpinClassFusion(v,
            p.Comparison is { } c ? new SpinClassMarks(c.Spinor, c.Lift) : null, parameters);
        Assert.Same(v.LiftFiber(), fusion.Fiber);
        if (p.Opposite == null)
        {
            Assert.Null(fusion.Opposite);
            Assert.Null(fusion.OppositeLift);
        }
        else
        {
            Assert.Equal(v.Orientation, fusion.Opposite!.Orientation);
            Assert.Equal(v.WittSign, fusion.Opposite.WittSign);
            Assert.Equal(p.Opposite, fusion.Opposite.Primary.Select(b => b is SpinFixedPrimary f
                ? f.Eigenvalue : ((SpinFreePrimary)b).QuadraticSign));
            Assert.Equal(p.Sign, fusion.OppositeLift!.Sign);
            Assert.Equal(p.Powers!, fusion.OppositeLift.Powers.Select(x =>
                new Power(x.Name, x.Negated, x.Frobenius, x.Exponent.ToString())));
        }
        Assert.Equal(p.Matches.Length, fusion.Matches.Count);
        foreach (var (row, actual) in p.Matches.Zip(fusion.Matches))
            Assert.Equal(row, actual.Select(x => new Test(x.Target, x.Power, x.Inverse, x.Reversals)));
        var marks = (from side in p.Opposite == null ? new[] { 0 } : [0, 1]
                     from spinor in new[] { 1, -1 }
                     from lift in new[] { 1, -1 }
                     select new SpinFusionMarks(side, spinor, lift)).ToArray();
        var center = fusion.Branches[0].ProjectiveOmega.Kernel;
        Assert.Equal(marks.Length, p.Translations.Length);
        foreach (var (m, row) in marks.Zip(p.Translations))
            Assert.Equal(row.Select(r => r.Value), center.Select(z => fusion.Translate(m, z)));
        Assert.Equal(p.Branches.Length, fusion.Branches.Count);
        foreach (var (expected, b) in p.Branches.Zip(fusion.Branches))
        {
            Assert.Equal(expected.Kind, b.Kind switch
            {
                SpinNegationKind.NoVolume => "no-volume", SpinNegationKind.Fixed => "fixed", _ => "distinct"
            });
            Assert.Equal(expected.Residues, b.ReversalResidues);
            Assert.Equal(expected.Classes.Select(m => m.Value), b.SpinClasses);
            Assert.Equal(expected.Indices, marks.Select(b.ClassIndex));
            SpinQuotientFusion[] images = [b.Spin, b.Omega, b.ProjectiveOmega, .. b.HalfSpin];
            Assert.Equal(expected.Images.Length, images.Length);
            foreach (var (image, target) in expected.Images.Zip(images))
            {
                Assert.Same(target, b.Quotient(target.Image));
                Assert.Equal(image.Kernel, target.Kernel.Select(Element));
                Assert.Equal(image.Stabilizer, target.Stabilizer.Select(Element));
                Assert.Equal((image.Quotient, image.VolumeIndex), (target.Quotient, target.VolumeIndex));
                Assert.Equal(Polynomial(image.Order), target.CentralizerOrder);
                Assert.Equal(image.Orbits.Length, target.Orbits.Count);
                foreach (var (indices, orbit) in image.Orbits.Zip(target.Orbits))
                {
                    Assert.Equal(indices, orbit);
                    foreach (var i in orbit)
                    {
                        var m = b.SpinClasses[i];
                        Assert.Equal(i, b.ClassIndex(m));
                        Assert.Equal(orbit, target.Kernel.Select(z => b.ClassIndex(fusion.Translate(m, z))).Distinct().Order());
                        Assert.Equal(target.Stabilizer, target.Kernel.Where(z => b.ClassIndex(fusion.Translate(m, z)) == i));
                    }
                }
            }
        }
        foreach (var input in p.Points)
        {
            var point = fusion.Specialize(input.Q, input.Values.ToDictionary(e => e.Key, e => Rational.Parse(e.Value)));
            Assert.Same(fusion.Branches[input.Branch], point.Branch);
            Assert.Equal(input.Sign, point.OppositeLiftSign);
            Assert.Same(fusion.Opposite, point.Opposite!.Projection);
        }
    }

    internal static string Element(SpinCentralElement value) => value switch
    {
        SpinCentralElement.Identity => "1", SpinCentralElement.Z => "z",
        SpinCentralElement.V0 => "V0", SpinCentralElement.V1 => "V1",
        _ => throw new InvalidDataException("Unknown central element.")
    };
}
