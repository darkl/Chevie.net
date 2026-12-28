using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SOEvenValueTests
{
    private sealed record Block(int Rank, string Form, string UnipotentLabel)
    {
        internal SOEvenBlock Value() => new(Rank, Form == "split" ? 1 : -1, UnipotentLabel);
    }
    private sealed record Profile(SpTorusFixture.Factor[] Primary, Block? PlusOne, Block? MinusOne, string Orientation)
    {
        internal SOEvenJordanClass Value(int dimension, int witt) => new(dimension, witt,
            Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
            PlusOne?.Value(), MinusOne?.Value(), Enum.Parse<SOOrientation>(Orientation, true));
    }
    private sealed record Power(string Orbit, string[] Exponent);
    private sealed record Term(string[] Coefficient, bool MinusOne, SpTorusFixture.Power[][] Arguments, Power[] Powers);
    private sealed record ContributionCase(string Coefficient, Exact Theta, Exact Contribution);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues,
        string Degree, Exact Value, ContributionCase[] Terms);
    private sealed record Pair(int Row, string RowLabel, Profile Profile, string[] Degree, Term[] Terms, Point[] Points);
    private sealed record Catalog(int Dimension, int Witt, Pair[] Pairs);
    private static readonly Catalog[] Samples = Read<Catalog>("so-even-values.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void LocalizesExactOrderedFourierCoefficientsDeterminantsAndSpinorPhases(int index)
    {
        var sample = Samples[index];
        var catalog = new SOEvenCharacterCatalog(sample.Dimension, sample.Witt);
        var rows = catalog.Characters(limit: sample.Pairs.Max(p => p.Row) + 1).Items;
        var classes = new Dictionary<string, SOEvenJordanClass>();
        foreach (var p in sample.Pairs)
        {
            var row = rows[p.Row];
            Assert.Equal(p.RowLabel, row.Label);
            var key = JsonSerializer.Serialize(p.Profile);
            if (!classes.TryGetValue(key, out var label))
                classes[key] = label = p.Profile.Value(sample.Dimension, sample.Witt);
            var f = catalog.Expression(row.Id, label);
            Assert.Same(row, f.Character);
            Assert.Same(label, f.Class);
            Assert.Equal(Polynomial(p.Degree), f.Degree);
            Check(p.Terms, p.Points, f, row.Label + " on " + label.Name);
        }
    }

    private sealed record NativeCase(int Dimension, int Witt, int Degree, int Sign, int[] Partition,
        string Orientation, Profile Profile, string[] CharacterDegree, Term[] Terms, Point[] Points);

    [Fact]
    public void RankEightNormsAndCharacterTransportMatchBothRelativeEmbeddings()
    {
        var samples = Read<NativeCase>("so-even-norms.json");
        var catalog = new SOEvenCharacterCatalog(16);
        var rows = new List<SOEvenCharacterFamily>();
        int? offset = 0;
        while (offset is int start && rows.Count < 2)
        {
            var page = catalog.Characters(start, 128);
            rows.AddRange(page.Items.Where(r => r.Positive == null && r.Negative == null &&
                r.Factors is [{ Degree: 2, Sign: 1 }] && r.Factors[0].Partition.SequenceEqual(new[] { 2, 2 })));
            offset = page.NextOffset;
        }
        Assert.Equal(2, rows.Count);
        foreach (var sample in samples)
        {
            var row = rows.Single(r => r.Orientation!.Value.ToString().Equals(sample.Orientation, StringComparison.OrdinalIgnoreCase));
            var label = sample.Profile.Value(sample.Dimension, sample.Witt);
            var f = catalog.Expression(row.Id, label);
            Assert.Equal(Polynomial(sample.CharacterDegree), f.Degree);
            if (sample.Terms.Length != 0)
            {
                Assert.Contains(f.Terms.SelectMany(t => t.Arguments).SelectMany(a => a),
                    p => p.NormFromDegree == 4 && p.NormToDegree == 2);
                Assert.NotEqual(Cyclotomic.Zero, sample.Points.Single(p => p.FieldSize == "5").Value.Number());
            }
            Check(sample.Terms, sample.Points, f, sample.Orientation + " / " + sample.Profile.Orientation);
        }
    }

    private static void Check(Term[] terms, Point[] points, SOEvenCharacterExpression f, string context)
    {
        Assert.True(terms.Length == f.Terms.Count, context + $" expected {terms.Length} terms, got {f.Terms.Count}");
        foreach (var (a, b) in terms.Zip(f.Terms))
        {
            Assert.True(Polynomial(a.Coefficient) == b.Coefficient, context + $" expected {Polynomial(a.Coefficient)}, got {b.Coefficient}");
            Assert.Equal(a.MinusOne, b.QuadraticMinusOne);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) Assert.Equal(x.Select(p => p.Value()), y);
            Assert.Equal(a.Powers.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))), b.QuadraticPowers);
        }
        Assert.Equal(terms.Any(t => t.MinusOne) ? 2 : 0, f.Branches.Count);
        foreach (var point in points)
        {
            var result = f.Specialize(BigInteger.Parse(point.FieldSize),
                point.Eigenvalues.ToDictionary(k => k.Key, k => Rational.Parse(k.Value)),
                point.Character.Select(BigInteger.Parse).ToArray());
            Assert.Equal(BigInteger.Parse(point.Degree), result.Degree);
            Assert.Equal(point.Value.Number(), result.Value);
            Assert.Equal(result.Value, result.Terms.Aggregate(Cyclotomic.Zero, (a, t) => a + t.Contribution));
            Assert.NotNull(point.Terms);
            Assert.Equal(point.Terms.Length, result.Terms.Count);
            foreach (var (expected, actual) in point.Terms.Zip(result.Terms))
            {
                Assert.Equal(Rational.Parse(expected.Coefficient), actual.Coefficient);
                Assert.Equal(expected.Theta.Number(), actual.Theta);
                Assert.Equal(expected.Contribution.Number(), actual.Contribution);
            }
        }
    }
}
