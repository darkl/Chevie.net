using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GSOClassTests
{
    private sealed record Block(int Rank, string Form, string UnipotentLabel, int[] Partition, string[] Labels)
    {
        internal SOEvenBlock Value(string? label = null) => new(Rank, Form == "split" ? 1 : -1, label ?? UnipotentLabel);
    }
    private sealed record Mark(Block? PlusOne, Block? MinusOne, Block? Exchanged);
    private sealed record Profile(string Kind, SpTorusFixture.Factor[] Primary, int ScalarOrder,
        Block? PlusOne, Block? MinusOne, string? ReturnLabel);
    private sealed record Input(string Name, long Degree);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Point(string FieldSize, Dictionary<string, string> Eigenvalues);
    private sealed record Entry(string Id, string Label, string Name, Profile Profile, string Orientation,
        int ScalarOrder, int FullScalarOrder, bool SelfDualFixed, bool Semisimple, Mark[] Marks,
        string[][] Representatives, Input[] Input, string[] Multiplicity, string[] FixedMultiplicity,
        Capacity[] Capacities, string[] Centralizer, string[] ClassSize, string[] Counts, Point[] Points);
    private sealed record Catalog(int Rank, int Witt, int Residue, string[] Fields, string[] Order,
        Entry[] Entries, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs);
    private static readonly Fixture Oracle = Read<Fixture>("gso-classes.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void PreservesNativeClassIdsMarksAndExactFixedMultiplierCounts(int index)
    {
        Assert.Equal("ff1fd7664ddee8f224063f5743d8d02581f2f124", Oracle.Revision);
        var sample = Oracle.Catalogs[index];
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
        {
            var catalog = new GSOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue);
            Assert.Equal(Polynomial(sample.Order), catalog.GroupOrder);
            var expected = sample.Entries.Where(e => (e.Profile.Kind == "square") ==
                (branch == MultiplierSquareClass.Square)).ToArray();
            var actual = catalog.ClassTypes.ToArray();
            Assert.Equal(expected.Select(e => e.Id), actual.Select(c => c.Id));
            Assert.Equal(actual.Select(c => c.Id), catalog.Classes(limit: actual.Length).Items.Select(c => c.Id));
            Assert.Null(catalog.Classes(limit: actual.Length).NextOffset);
            foreach (var (e, family) in expected.Zip(actual))
            {
                var c = family.Class;
                Assert.Equal(e.Label, family.Label);
                Assert.Equal(e.Name, c.SourceName);
                Assert.Equal(e.Orientation, c.Orientation.ToString().ToLowerInvariant());
                Assert.Equal(e.ScalarOrder, c.ScalarOrder);
                Assert.Equal(e.FullScalarOrder, c.FullScalarOrder);
                Assert.Equal(e.SelfDualFixed, c.SelfDualFixed);
                Assert.Equal(e.Semisimple, c.IsSemisimple);
                Assert.Equal(Polynomial(e.Multiplicity), family.Multiplicity);
                Assert.Equal(Polynomial(e.FixedMultiplicity), c.ClassMultiplicity);
                Assert.Equal(Polynomial(e.Centralizer), c.CentralizerOrder);
                Assert.Equal(Polynomial(e.ClassSize), c.ClassSize);
                Assert.Equal(catalog.GroupOrder, c.CentralizerOrder * c.ClassSize);
                Assert.Equal(e.Input.Select(i => (i.Name, i.Degree)), c.Inputs);
                Assert.Equal(e.Capacities.Select(p => (p.Degree, p.Sign, p.Required, Polynomial(p.Available))), c.OrbitCapacities);
                Assert.Equal(e.Representatives.Select(r => string.Join("|", r)),
                    c.Representatives.Select(r => string.Join("|", r)));
                Assert.Equal(e.Marks.Length, c.RationalMarks.Count);
                foreach (var (a, b) in e.Marks.Zip(c.RationalMarks))
                {
                    Same(a.PlusOne, b.Positive); Same(a.MinusOne, b.Negative); Same(a.Exchanged, b.Exchanged);
                }
                var parts = e.Profile.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray();
                GSOJordanClass roundTrip;
                if (branch == MultiplierSquareClass.Square)
                {
                    var labels = e.Representatives[0]; var k = 0;
                    var plus = e.Profile.PlusOne?.Value(labels[k++]);
                    var minus = e.Profile.MinusOne?.Value(labels[k]);
                    var so = new SOEvenJordanClass(2 * sample.Rank, sample.Witt, parts, plus, minus,
                        Enum.Parse<SOOrientation>(e.Orientation, true));
                    roundTrip = catalog.ClassInfo(so, e.FullScalarOrder);
                }
                else roundTrip = catalog.ClassInfo(parts, c.Exchanged, e.FullScalarOrder,
                    Enum.Parse<SOOrientation>(e.Orientation, true));
                Assert.Equal(c.TypeName, roundTrip.TypeName);
                foreach (var (q, count) in sample.Fields.Zip(e.Counts))
                {
                    Assert.Equal(BigInteger.Parse(count), c.Multiplicity(BigInteger.Parse(q)));
                    Assert.Equal(BigInteger.Parse(count) > 0, c.ClassExists(BigInteger.Parse(q)));
                }
                Assert.Equal(c.TypeName, catalog.Class(e.Id).Class.TypeName);
            }
            var mass = actual.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Class.ClassMultiplicity * f.Class.ClassSize);
            Assert.Equal(catalog.GroupOrder.DivideExact(LaurentPolynomial.Variable - 1), mass);
            Assert.Equal(actual.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Class.ClassMultiplicity), catalog.ClassCountFormula);
            foreach (var total in sample.Totals)
            {
                var q = BigInteger.Parse(total[0]); var count = BigInteger.Parse(total[branch == MultiplierSquareClass.Square ? 1 : 2]);
                Assert.Equal(count, catalog.ClassCount(q));
                Assert.Equal(count * (q - 1) / 2, catalog.MultiplierBranchClassCount(q));
                Assert.Equal(actual.Where(c => c.Class.Multiplicity(q) > 0).Select(c => c.Id),
                    catalog.Specialize(q).Select(c => c.Family.Id));
            }
            var semi = new GSOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue, semisimpleOnly: true);
            Assert.Equal(actual.Where(c => c.Class.IsSemisimple).Select(c => c.Id), semi.ClassTypes.Select(c => c.Id));
            Assert.Equal(actual.Take(2).Select(c => c.Id), catalog.Classes(limit: 2).Items.Select(c => c.Id));
        }

        static void Same(Block? expected, SOEvenBlock? actual)
        {
            if (expected is null) { Assert.Null(actual); return; }
            Assert.NotNull(actual);
            Assert.Equal(expected.Rank, actual.Rank);
            Assert.Equal(expected.Form == "split" ? 1 : -1, actual.WittSign);
            Assert.Equal(expected.Partition, actual.Partition);
            Assert.Equal(expected.Labels, actual.Labels);
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ValidatesNativeScalarRootsSignedPrimariesAndDecoratedNegation(int index)
    {
        var sample = Oracle.Catalogs[index];
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
        {
            var catalog = new GSOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue);
            var reopened = new GSOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue);
            foreach (var e in sample.Entries.Where(e => (e.Profile.Kind == "square") ==
                (branch == MultiplierSquareClass.Square)))
                foreach (var point in e.Points)
                {
                    var c = catalog.Class(e.Id).Class;
                    var q = BigInteger.Parse(point.FieldSize);
                    var values = point.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                    c.ValidateRepresentative(q, values);
                    reopened.Class(e.Id).Class.ValidateRepresentative(q, values);
                    var bad = new Dictionary<string, Rational>(values) { ["c"] = values["c"] + new Rational(1, 3) };
                    Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(q, bad));
                    bad = new(values) { ["unexpected"] = Rational.Zero };
                    Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(q, bad));
                    bad = new(values); bad.Remove("mu");
                    Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(q, bad));
                }
        }
    }
}
