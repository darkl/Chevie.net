using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpinOrbitTests
{
    private sealed record Slot(int Degree, int Sign, bool Exchanged, int[] First, int[] Second, string[] Modulus);
    private sealed record Profile(int OppositeSize, int Order, int Reversals, string Label, Slot[] Coordinates);
    private sealed record Supply(int Degree, int Sign, bool Exchanged, int? Quadratic, int Required, string[] Available);
    private sealed record Point(string[] Residues, string[] Phases, string Multiplier);
    private sealed record Pool(bool[] Increasing, int?[] Quadratic, Supply[] Capacities,
        string[] Multiplicity, Point[] Points, string[][] Invalid);
    private sealed record Branch(int Residue, string Field, bool Vector, int CoveringSign, int Minus, int Two,
        int[] ProfileIndices, int[] PoolIndices, Pool[] Pools, Supply[] Supplies);
    private sealed record Fixture(string Revision, int Rank, Profile[] Labels, Branch[] Branches);
    private static readonly Fixture Oracle = Read<Fixture>("spin-orbits.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Branches.Length));

    private static SpinOrbitCatalog Open(Branch branch) => branch.Vector
        ? SpinOrbitCatalog.Vector(Oracle.Rank, branch.Residue)
        : SpinOrbitCatalog.Dual(Oracle.Rank, branch.Residue, branch.CoveringSign);

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeOrderDecorationsAndSymbolicPoolsAreExact(int index)
    {
        Assert.Equal("4c958b14cd759aeb6cb729f856951ec0b33d3b76", Oracle.Revision);
        var b = Oracle.Branches[index];
        var catalog = Open(b);
        Assert.Equal((Oracle.Rank, b.Residue, b.Vector, b.CoveringSign, b.Minus, b.Two),
            (catalog.Rank, catalog.QMod8, catalog.IsVector, catalog.CoveringSign, catalog.MinusOneSign, catalog.TwoSign));
        var families = catalog.Page(limit: b.ProfileIndices.Length);
        Assert.Null(families.NextOffset);
        Assert.Equal(b.ProfileIndices.Length, families.Items.Count);
        Assert.Equal(families.Items.Count, families.Items.Select(f => f.Id).Distinct().Count());
        var replay = Open(b);
        for (var i = 0; i < families.Items.Count; i++)
        {
            var expected = Oracle.Labels[b.ProfileIndices[i]];
            var pool = b.Pools[b.PoolIndices[i]];
            var family = families.Items[i];
            Assert.Same(family, catalog.Family(family.Id));
            Assert.Equal(family.Label, replay.Family(family.Id).Label);
            Assert.Equal((expected.OppositeSize, expected.Order, expected.Reversals, expected.Label),
                (family.OppositeSize, family.SideComparison, family.NegationReversals, family.Label));
            Assert.Equal(expected.Coordinates.Length, family.Coordinates.Count);
            for (var j = 0; j < expected.Coordinates.Length; j++)
            {
                var slot = expected.Coordinates[j];
                var coordinate = family.Coordinates[j];
                CheckPool(coordinate.Pool, slot.Degree, slot.Sign, slot.Exchanged, pool.Quadratic[j]);
                Assert.Equal(slot.First, coordinate.First);
                Assert.Equal(slot.Second, coordinate.Second);
                Assert.Equal(Polynomial(slot.Modulus), coordinate.Modulus);
                Assert.Equal((b.Vector ? "x" : "k") + (j + 1), coordinate.Name);
                Assert.Equal(pool.Increasing[j], coordinate.Increasing);
            }
            Assert.Equal(Polynomial(pool.Multiplicity), family.Multiplicity);
            Assert.Equal(pool.Capacities.Length, family.Capacities.Count);
            foreach (var (capacity, actual) in pool.Capacities.Zip(family.Capacities))
            {
                CheckPool(actual.Pool, capacity.Degree, capacity.Sign, capacity.Exchanged, capacity.Quadratic);
                Assert.Equal((capacity.Required, Polynomial(capacity.Available)), (actual.Required, actual.Available));
            }
        }
        foreach (var s in b.Supplies)
            Assert.Equal(Polynomial(s.Available), catalog.Available(s.Degree, s.Sign, s.Exchanged, s.Quadratic));
    }

    private static void CheckPool(SpinOrbitPool pool, int degree, int sign, bool exchanged, int? quadratic) =>
        Assert.Equal((degree, sign, exchanged, quadratic), (pool.Degree, pool.Sign, pool.Exchanged, pool.QuadraticSign));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedPrimitiveStartsAndRejectedMarksMatchTheReference(int index)
    {
        var b = Oracle.Branches[index];
        var q = BigInteger.Parse(b.Field);
        var families = Open(b).Families.ToArray();
        var seen = new HashSet<int>();
        for (var i = 0; i < families.Length; i++)
        {
            var pool = b.Pools[b.PoolIndices[i]];
            var family = families[i];
            Assert.Equal(pool.Points.Length, family.Count(q));
            if (!seen.Add(b.PoolIndices[i])) continue;
            var tuples = family.Representatives(q).ToArray();
            Assert.Equal(pool.Points.Length, tuples.Length);
            foreach (var (expected, tuple) in pool.Points.Zip(tuples))
            {
                Assert.Same(family, tuple.Family);
                Assert.Equal(q, tuple.FieldSize);
                Assert.Equal(Rational.Parse(expected.Multiplier), tuple.Multiplier);
                Assert.Equal(expected.Residues.Select(BigInteger.Parse), tuple.Residues);
                Assert.Equal(expected.Phases.Select(Rational.Parse), tuple.Phases);
                var direct = family.Representative(q, tuple.Residues);
                Assert.Equal(tuple.Phases, direct.Phases);
                Assert.Equal(tuple.Multiplier, direct.Multiplier);
            }
            foreach (var invalid in pool.Invalid)
                Assert.Throws<ArgumentException>(() => family.Representative(q, invalid.Select(BigInteger.Parse).ToArray()));
        }
        Assert.Equal(b.Pools.Length, seen.Count);
    }
}
