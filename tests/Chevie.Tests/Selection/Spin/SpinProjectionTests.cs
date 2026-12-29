using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpinProjectionTests
{
    private sealed record Mark(int Spinor, int Lift)
    {
        internal SpinClassMarks Value => new(Spinor, Lift);
    }

    private sealed record Fiber(Mark[] Stabilizer, Mark[] Representatives, int[] Indices, string Ratio);
    private sealed record Block(int? Eigenvalue, int[] Partition, int[]? Signs, int Degree, int Sign,
        int Quadratic, string? Name, bool Negated);
    private sealed record Orbit(int Primary, int Degree, bool Inverse, string Phase);
    private sealed record Point(string[] Residues, Orbit[] Orbits);
    private sealed record Profile(string Returns, bool OrderFour, int? ReversalResidue, int[] Primary,
        string Orientation, int Centralizer, int Multiplicity, int? Fiber, int? Point);
    private sealed record Branch(int Dimension, int Witt, int Field, int? Norm, int[] Indices);
    private sealed record Fixture(string Revision, Branch[] Catalogs, Profile[] Profiles,
        Block[] Primaries, string[][] Orders, Fiber[] Fibers, Point[] Points);
    private static readonly Fixture Oracle = Read<Fixture>("spin-projections.json").Single();
    private static readonly SpinClassMarks[] Marks = [new(1, 1), new(1, -1), new(-1, 1), new(-1, -1)];
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedProjectionLabelsAndLiftCosetsMatchThePinnedSource(int index)
    {
        Assert.Equal("4c958b14cd759aeb6cb729f856951ec0b33d3b76", Oracle.Revision);
        var b = Oracle.Catalogs[index];
        var catalog = new SpinProjectionCatalog(b.Dimension, b.Field % 8, b.Witt, b.Norm);
        var page = catalog.Page(limit: b.Indices.Length);
        Assert.Null(page.NextOffset);
        Assert.Equal(b.Indices.Length, page.Items.Count);
        Assert.Equal(page.Items.Count, page.Items.Select(f => f.Id).Distinct().Count());
        foreach (var (i, family) in b.Indices.Zip(page.Items))
        {
            var p = Oracle.Profiles[i];
            Assert.Same(family, catalog.Family(family.Id));
            Assert.Equal((p.Returns, p.OrderFour, p.ReversalResidue),
                (family.Orbits.Label, family.HasOrderFour, family.ReversalResidue));
            Assert.Equal(Polynomial(Oracle.Orders[p.Multiplicity]), family.Orbits.Multiplicity);
            var v = family.Projection;
            Assert.Equal((b.Dimension, b.Witt, b.Field % 8, b.Norm ?? 1),
                (v.Dimension, v.WittSign, v.QMod8, v.SpinorNorm));
            Assert.Equal(p.Orientation, v.Orientation.ToString().ToLowerInvariant());
            Assert.Equal(Polynomial(Oracle.Orders[p.Centralizer]), v.CentralizerOrder);
            var blocks = p.Primary.Select(j => Oracle.Primaries[j]).ToArray();
            Assert.Equal(blocks.Length, v.Primary.Count);
            foreach (var (block, actual) in blocks.Zip(v.Primary))
            {
                Assert.Equal(block.Partition, actual.Partition);
                if (block.Eigenvalue is int eigenvalue)
                {
                    var fixedBlock = Assert.IsType<SpinFixedPrimary>(actual);
                    Assert.Equal(eigenvalue, fixedBlock.Eigenvalue);
                    Assert.Equal(block.Signs!, fixedBlock.Signs);
                }
                else
                {
                    var free = Assert.IsType<SpinFreePrimary>(actual);
                    Assert.Equal((block.Degree, block.Sign, block.Quadratic),
                        (free.Block.Degree, free.Block.Sign, free.QuadraticSign));
                }
            }
            Assert.Equal(blocks.Where(x => x.Name != null).Select(x => (x.Name!, x.Negated)), family.FreeParameters);
            if (p.Fiber is int f) CheckFiber(Oracle.Fibers[f], v);
            else Assert.Throws<InvalidOperationException>(() => v.LiftFiber());
            var count = family.Orbits.Count(b.Field);
            Assert.Equal(p.Point.HasValue, count > 0);
            if (p.Point is int k) CheckPoint(Oracle.Points[k], family, b.Field);
        }
    }

    private static void CheckFiber(Fiber expected, SpinVectorClass projection)
    {
        var fiber = projection.LiftFiber();
        Assert.Same(projection, fiber.Projection);
        Assert.Equal(expected.Stabilizer.Select(x => x.Value), fiber.Stabilizer);
        Assert.Equal(expected.Representatives.Select(x => x.Value), fiber.Representatives);
        Assert.Equal(expected.Indices, Marks.Select(fiber.ClassIndex));
        var ratio = Rational.Parse(expected.Ratio);
        Assert.Equal(ratio, fiber.CentralizerRatio);
        Assert.Equal(projection.CentralizerOrder * ratio, fiber.CentralizerOrder);
    }

    private static void CheckPoint(Point expected, SpinProjectionFamily family, int q)
    {
        var residues = expected.Residues.Select(BigInteger.Parse).ToArray();
        var point = family.Representative(q, residues);
        Assert.Equal(expected.Orbits.Select(o => (o.Primary, o.Degree, o.Inverse, Rational.Parse(o.Phase))),
            point.LinearOrbits);
        Assert.Equal(residues, point.Starts!.Residues);
        var direct = family.Projection.Specialize(q, point.FreePhases);
        Assert.Equal(point.LinearOrbits, direct.LinearOrbits);
        Assert.Equal(point.FieldSize, direct.FieldSize);
        Assert.Null(direct.Starts);
    }
}
