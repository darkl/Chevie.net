using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpinCharacterTests
{
    private sealed record Weight(int? Coordinate, string[] Slope, string[] Offset);
    private sealed record Congruence(int Modulus, int Offset, int[] Weights);
    private sealed record Condition(Congruence? Volume, Congruence? Test);
    private sealed record Kernel(int Quotient, int VolumeIndex, int[][]? Orbits);
    private sealed record Point(string[] Digits, int Source, int Member, string Degree, Exact[]? Volumes,
        bool Projective, Kernel[] Kernels, int[][]? Actions, string[]? Character, string[]? Phases);
    private sealed record Family(string Id, string Label, int Index, int Sign, int?[] Marks, string[] Inputs,
        string[] Degree, string[] Multiplicity, Condition[] Tests, int? Cocycle, Weight[]? Weights, Point? Point);
    private sealed record Catalog(string Kind, int Dimension, int Q, int Witt, int? Quotient, int Offset,
        int? NextOffset, Family[] Families);
    private sealed record Fixture(string Revision, Catalog[] Data);
    private static readonly Fixture Oracle = Read<Fixture>("spin-characters.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Data.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeIdsDegreeChartsAndMarkedCentralCharacters(int index)
    {
        Assert.Equal("4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7", Oracle.Revision);
        var c = Oracle.Data[index];
        var image = (c.Kind, c.Quotient) switch
        {
            ("spin", null) => SpinImage.Spin,
            ("omega", null) => SpinImage.Omega,
            ("pomega", null) => SpinImage.ProjectiveOmega,
            ("half-spin-image", 0) => SpinImage.HalfSpinImage0,
            ("half-spin-image", 1) => SpinImage.HalfSpinImage1,
            _ => throw new InvalidDataException("Unknown finite image.")
        };
        var catalog = new SpinCharacterCatalog(c.Dimension, c.Q % 8, c.Witt, image);
        var page = catalog.Page(c.Offset, c.Families.Length);
        Assert.Equal(c.NextOffset, page.NextOffset);
        Assert.Equal(c.Families.Length, page.Items.Count);
        foreach (var (e, f) in c.Families.Zip(page.Items))
        {
            Assert.Equal(e.Id, f.Id);
            Assert.Same(f, catalog.Family(e.Id));
            Assert.Equal(e.Label, f.Label);
            Assert.Equal(e.Index, f.Index);
            Assert.Equal(e.Sign, f.CoveringSign);
            Assert.Equal(e.Marks, f.Orbits.Coordinates.Select(t => t.Pool.QuadraticSign));
            Assert.Equal(e.Inputs, f.Inputs);
            Assert.Equal(Polynomial(e.Degree), f.Degree);
            Assert.Equal(Polynomial(e.Multiplicity), f.Multiplicity);
            Assert.Equal(e.Tests.Length, f.Sources.Count);
            foreach (var (test, source) in e.Tests.Zip(f.Sources))
            {
                Check(test.Volume, source.Volume);
                Check(test.Test, source.Eligibility);
                Assert.Equal(e.Cocycle, source.OrderedCocycle);
                Assert.Equal(e.Weights?.Length ?? 0, source.Weights.Count);
                foreach (var (weight, actual) in (e.Weights ?? []).Zip(source.Weights))
                {
                    Assert.Equal(weight.Coordinate, actual.Coordinate);
                    Assert.Equal(Polynomial(weight.Slope), actual.Slope);
                    Assert.Equal(Polynomial(weight.Offset), actual.Offset);
                }
            }
            Assert.Equal(e.Point != null, f.Count(c.Q) > 0);
            if (e.Point is not { } p) continue;
            var row = f.Representative(c.Q, p.Digits.Select(BigInteger.Parse).ToArray());
            Assert.Same(f.Sources[p.Source], row.Source);
            Assert.Equal(e.Index, row.Index);
            Assert.Equal(p.Member, row.Member);
            Assert.Equal(BigInteger.Parse(p.Degree), row.Degree);
            Assert.Equal(p.Projective, row.ProjectiveOmega);
            Assert.Equal((p.Volumes ?? []).Select(x => x.Number()), row.Volumes);
            Assert.Equal((p.Character ?? []).Select(BigInteger.Parse), row.Exponents);
            Assert.Equal((p.Phases ?? []).Select(Rational.Parse), row.Phases);
            Assert.Equal(p.Kernels.Length, row.HalfSpin.Count);
            foreach (var (kernel, actual) in p.Kernels.Zip(row.HalfSpin))
            {
                Assert.Equal(kernel.Quotient, actual.Quotient);
                Assert.Equal(kernel.VolumeIndex, actual.VolumeIndex);
                CheckOrbits(kernel.Orbits, actual.Orbits);
            }
            CheckOrbits(p.Actions, row.VolumeActions);
        }
    }

    private static void Check(Congruence? expected, SpinVolumeCongruence? actual)
    {
        if (expected == null) { Assert.Null(actual); return; }
        Assert.NotNull(actual);
        Assert.Equal(4, expected.Modulus);
        Assert.Equal(expected.Offset, actual.Offset);
        Assert.Equal(expected.Weights, actual.Weights);
    }

    private static void CheckOrbits(int[][]? expected, IReadOnlyList<IReadOnlyList<int>>? actual)
    {
        if (expected == null) { Assert.Null(actual); return; }
        Assert.NotNull(actual);
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (e, a) in expected.Zip(actual)) Assert.Equal(e, a);
    }
}
