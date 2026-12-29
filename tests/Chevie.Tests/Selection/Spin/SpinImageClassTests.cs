using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpinImageClassTests
{
    private sealed record Mark(int Side, int Spinor, int Lift);
    private sealed record Point(string[] Residues, int Lift, string[] Phases);
    private sealed record Family(string Id, string Label, Mark Marks, int[] Orbit, string[] Stabilizer,
        Point? Point, string[] Multiplicity, string[] Centralizer, string[] Size);
    private sealed record Catalog(int Dimension, int Q, int Witt, string Kind, int? Quotient, Family[] Families,
        int? Next, string[] Order, string[]? Count);
    private sealed record Fixture(string Revision, Catalog[] Data);
    private static readonly Fixture Oracle = Read<Fixture>("spin-image-classes.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Data.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedFiniteImageIdsAndRepresentativesMatchTheSource(int index)
    {
        Assert.Equal("4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7", Oracle.Revision);
        var c = Oracle.Data[index];
        var target = (c.Kind, c.Quotient) switch
        {
            ("spin", null) => SpinImage.Spin,
            ("omega", null) => SpinImage.Omega,
            ("pomega", null) => SpinImage.ProjectiveOmega,
            ("half-spin-image", 0) => SpinImage.HalfSpinImage0,
            ("half-spin-image", 1) => SpinImage.HalfSpinImage1,
            _ => throw new InvalidDataException("Unknown finite image.")
        };
        var catalog = new SpinClassCatalog(c.Dimension, c.Q % 8, c.Witt, target);
        var replay = new SpinClassCatalog(c.Dimension, c.Q % 8, c.Witt, target);
        Assert.Equal(Polynomial(c.Order), catalog.GroupOrder);
        if (c.Count != null) Assert.Equal(Polynomial(c.Count), catalog.ClassNumber);
        var page = catalog.Page(limit: c.Families.Length);
        Assert.Equal(c.Next, page.NextOffset);
        Assert.Equal(c.Families.Length, page.Items.Count);
        foreach (var (e, f) in c.Families.Zip(page.Items))
        {
            Assert.Equal(e.Id, f.Id);
            Assert.Equal(e.Label, replay.Family(e.Id).Label);
            Assert.Same(f, catalog.Family(e.Id));
            Assert.Equal(new SpinFusionMarks(e.Marks.Side, e.Marks.Spinor, e.Marks.Lift), f.Marks);
            Assert.Equal(e.Orbit, f.Orbit);
            Assert.Equal(e.Stabilizer, f.Quotient.Stabilizer.Select(SpinFusionTests.Element));
            Assert.Equal(target, f.Quotient.Image);
            Assert.Equal(Polynomial(e.Multiplicity), f.Multiplicity);
            Assert.Equal(Polynomial(e.Centralizer), f.CentralizerOrder);
            Assert.Equal(Polynomial(e.Size), f.ClassSize);
            Assert.Equal(catalog.GroupOrder, f.CentralizerOrder * f.ClassSize);
            Assert.Equal(e.Point != null, f.Count(c.Q) > 0);
            if (e.Point is not { } point) continue;
            var digits = point.Residues.Select(BigInteger.Parse).ToArray();
            var result = f.Representative(c.Q, digits);
            Assert.Equal(digits, result.Vector.Starts!.Residues);
            Assert.Same(f.Projection, result.Vector.Projection);
            Assert.Equal(point.Lift, result.Lift);
            Assert.Equal(e.Marks.Spinor, result.Spinor);
            Assert.Equal(point.Phases.Select(Rational.Parse), result.Vector.FreePhases);
            Assert.Equal(f.CentralizerOrder.Evaluate(c.Q), new Rational(result.CentralizerOrder));
            Assert.Equal(f.ClassSize.Evaluate(c.Q), new Rational(result.ClassSize));
        }
    }
}
