using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SOEvenOrientationTests
{
    private sealed record Block(int Rank, string Form, string UnipotentLabel)
    {
        internal SOEvenBlock Value() => new(Rank, Form == "split" ? 1 : -1, UnipotentLabel);
    }
    private sealed record Profile(SpTorusFixture.Factor[] Primary, Block? PlusOne, Block? MinusOne, string Orientation);
    private sealed record Labels(string? PlusOne, string? MinusOne);
    private sealed record Entry(string Name, string OrthogonalName, Profile Profile, Labels[] Labels,
        string Component, string Stabilizer, bool Semisimple, string[] Multiplicity, string[] Connected,
        string[] Centralizer, string[] Counts);
    private sealed record Cycle(int[] Indices, int Length, int Sign, bool OddFrame);
    private sealed record Term(string[] Coefficient, SpTorusFixture.Power[] Arguments);
    private sealed record Point(int FieldSize, Dictionary<string, string> Eigenvalues, int[] Character, Exact Value);
    private sealed record Sum(int Index, int[] Word, int[] NativeWord, int[] Image, Cycle[] Cycles, Term[] Terms, Point[] Values);
    private sealed record Catalog(int Dimension, int Witt, Entry[] Entries, Sum[] Cases);
    private static readonly Catalog[] Samples = Read<Catalog>("so-even-orientation.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void KeepsEveryOrderedClassAndConnectedLabelTuple(int index)
    {
        var sample = Samples[index];
        var catalog = new SOEvenClassCatalog(sample.Dimension, sample.Witt);
        var page = catalog.Classes(limit: sample.Entries.Length);
        Assert.Null(page.NextOffset);
        Assert.Equal(sample.Entries.Length, page.Items.Count);
        var mass = LaurentPolynomial.Zero;
        foreach (var (e, c) in sample.Entries.Zip(page.Items))
        {
            Assert.Equal(e.Name, c.Name);
            Assert.Equal(e.OrthogonalName, c.OrthogonalName);
            Assert.Equal(e.Profile.Orientation, c.Orientation.ToString().ToLowerInvariant());
            Assert.Equal(e.Semisimple, c.IsSemisimple);
            Assert.Equal(int.Parse(e.Component), c.ComponentGroupOrder);
            Assert.Equal(int.Parse(e.Stabilizer), c.ComponentStabilizerOrder);
            Assert.Equal(e.Labels.Select(t => (t.PlusOne, t.MinusOne)), c.ConnectedLabels);
            Assert.Equal(Polynomial(e.Multiplicity), c.ClassMultiplicity);
            Assert.Equal(Polynomial(e.Connected), c.ConnectedOrder);
            Assert.Equal(Polynomial(e.Centralizer), c.CentralizerOrder);
            var actual = catalog.ClassInfo(e.Profile.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
                e.Profile.PlusOne?.Value(), e.Profile.MinusOne?.Value(), Enum.Parse<SOOrientation>(e.Profile.Orientation, true));
            Assert.Equal(c.Name, actual.Name);
            foreach (var (q, expected) in new[] { 3, 5, 9 }.Zip(e.Counts))
                Assert.Equal(BigInteger.Parse(expected), c.Multiplicity(q));
            mass += c.ClassMultiplicity * c.ClassSize;
        }
        Assert.Equal(catalog.GroupOrder, mass);
        var semisimple = new SOEvenClassCatalog(sample.Dimension, sample.Witt, semisimpleOnly: true);
        Assert.Equal(sample.Entries.Where(e => e.Semisimple).Select(e => e.Name),
            semisimple.Classes(limit: sample.Entries.Length).Items.Select(c => c.Name));
        Assert.Equal(page.Items.Take(2).Select(c => c.Name), catalog.Classes(limit: 2).Items.Select(c => c.Name));
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrientedSymbolicTorusTransportAndExactValues(int index)
    {
        var sample = Samples[index];
        var catalog = new SOEvenClassCatalog(sample.Dimension, sample.Witt);
        var classes = catalog.Classes(limit: sample.Entries.Length).Items;
        foreach (var e in sample.Cases)
        {
            var names = e.Cycles.Select((_, i) => $"eta{i + 1}").ToArray();
            var f = catalog.Expression(e.Word, classes[e.Index], names);
            Assert.Equal(e.Image, f.FrobeniusImages);
            Assert.Equal(e.Cycles.Select(c => c.Length), f.TorusDegrees);
            Assert.Equal(e.Cycles.Select(c => c.Sign), f.TorusSigns);
            Assert.Equal(e.Cycles.Select(c => c.OddFrame), f.TorusOddFrames);
            Assert.True(e.Terms.Length == f.Terms.Count, classes[e.Index].Name + " on word " + string.Join(",", e.Word) +
                $" expected {e.Terms.Length} points, got {f.Terms.Count}");
            foreach (var (a, b) in e.Terms.Zip(f.Terms))
            {
                Assert.True(Polynomial(a.Coefficient) == b.Coefficient, classes[e.Index].Name +
                    " on word " + string.Join(",", e.Word) + $" expected {Polynomial(a.Coefficient)}, got {b.Coefficient}");
                Assert.Equal(a.Arguments.Select(p => p.Value()), b.Atoms.Select(t =>
                    new SpDeterminantPower(t.Orbit, t.FieldDegree, t.FrobeniusPower,
                        t.Root, null, null, false, t.Inverted ? -1 : 1)));
            }
            foreach (var p in e.Values)
            {
                var value = f.Specialize(p.FieldSize,
                    p.Eigenvalues.ToDictionary(t => t.Key, t => Rational.Parse(t.Value)),
                    p.Character.Select(k => (BigInteger)k).ToArray());
                Assert.Equal(p.Value.Number(), value.Value);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (a, t) => a + t.Contribution));
            }
        }
    }
}
