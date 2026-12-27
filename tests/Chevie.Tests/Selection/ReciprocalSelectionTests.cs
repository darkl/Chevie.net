using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class ReciprocalSelectionTests
{
    private sealed record Profile(SpTorusFixture.Factor[] Slots, JsonElement[][] Capacities,
        string[] Multiplicity, string[] Counts);
    private sealed record Mark(int[][]? Positive, int[][]? Negative, int Sign, int Rank, string? Label,
        int? DiscriminantSign, string? Form);
    private sealed record Entry(int Index, string Id, string Label, int Profile, Mark[] Marks, string[]? Centralizer);
    private sealed record Side(int Count, Entry[] Entries);
    private sealed record Catalog(string Kind, int Rank, Profile[] Profiles, Side Rows, Side Columns);
    private static readonly Catalog[] Samples = Read<Catalog>("reciprocal-selection.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedProfilesFixedMarksAndCountsMatchThePublicSelector(int index)
    {
        var sample = Samples[index];
        var selector = sample.Kind == "sp" ? OrdinaryCharacterSelector.Sp(sample.Rank)
            : OrdinaryCharacterSelector.SOOdd(sample.Rank);
        var rows = selector.Characters(limit: sample.Rows.Count);
        var columns = selector.Classes(limit: sample.Columns.Count);
        Assert.Equal(sample.Rows.Count, rows.Items.Count);
        Assert.Equal(sample.Columns.Count, columns.Items.Count);
        Assert.Null(rows.NextOffset);
        Assert.Null(columns.NextOffset);

        foreach (var e in sample.Rows.Entries)
        {
            var r = rows.Items[e.Index];
            Compare(e, r, 'k');
            var m = Assert.Single(e.Marks);
            Assert.Equal(m.Positive![0], r.Positive.Upper);
            Assert.Equal(m.Positive[1], r.Positive.Lower);
            if (m.Negative!.Length == 0) Assert.Null(r.Negative);
            else
            {
                Assert.Equal(m.Negative[0], r.Negative!.Upper);
                Assert.Equal(m.Negative[1], r.Negative.Lower);
            }
        }
        foreach (var e in sample.Columns.Entries)
        {
            var c = columns.Items[e.Index];
            Compare(e, c, 'x');
            Assert.Equal(e.Marks.Length, c.Blocks.Count);
            var pairs = c.TracePairs.ToArray();
            Assert.Equal(c.Orbits.Count, pairs.Length);
            foreach (var (orbit, (x, inverse)) in c.Orbits.Zip(pairs))
            {
                Assert.Equal(new SpDeterminantPower(orbit.Name, orbit.FieldDegree, 0, null, null, null, false, 1), x);
                Assert.Equal(x with { Exponent = -1 }, inverse);
            }
            foreach (var (m, b) in e.Marks.Zip(c.Blocks))
            {
                Assert.Equal((m.Sign, m.Rank, m.Label, m.DiscriminantSign),
                    (b.Sign, b.Rank, b.Label, b.DiscriminantSign));
                Assert.Equal<int?>(m.Form switch { "split" => 1, "nonsplit" => -1, _ => null }, b.WittSign);
            }
            if (e.Centralizer != null) Assert.Equal(Polynomial(e.Centralizer), c.CentralizerOrder);
        }
        Assert.Equal(rows.Items.Aggregate(LaurentPolynomial.Zero, (a, r) => a + r.Multiplicity),
            columns.Items.Aggregate(LaurentPolynomial.Zero, (a, c) => a + c.Multiplicity));
        if (sample.Rank <= 3)
            Assert.Equal(selector.GroupOrder, columns.Items.Aggregate(LaurentPolynomial.Zero,
                (a, c) => a + c.Multiplicity * selector.GroupOrder.DivideExact(c.CentralizerOrder)));

        void Compare(Entry e, ReciprocalFamily f, char prefix)
        {
            Assert.Equal(e.Label, f.Label);
            Assert.Equal(e.Id, f.Id);
            var p = sample.Profiles[e.Profile];
            Assert.Equal(Polynomial(p.Multiplicity), f.Multiplicity);
            Assert.Equal(p.Slots.Length, f.Orbits.Count);
            for (var i = 0; i < p.Slots.Length; i++)
            {
                var a = p.Slots[i];
                var b = f.Orbits[i];
                Assert.Equal(($"{prefix}{i + 1}", a.Degree, a.Sign), (b.Name, b.Degree, b.Sign));
                Assert.Equal(a.Partition, b.Partition);
                Assert.Equal(LaurentPolynomial.Variable.Pow(a.Degree) - a.Sign, b.Modulus);
                Assert.Equal(a.Sign == 1 ? a.Degree : 2L * a.Degree, b.FieldDegree);
                Assert.Equal<int?>(a.Sign == 1 ? null : a.Degree, b.NormToDegree);
            }
            Assert.Equal(p.Capacities.Length, f.Capacities.Count);
            foreach (var (a, b) in p.Capacities.Zip(f.Capacities))
            {
                Assert.Equal((a[0].GetInt32(), a[1].GetInt32(), a[2].GetInt32()), (b.Degree, b.Sign, b.Required));
                Assert.Equal(Polynomial(a[3].Deserialize<string[]>()!), b.Available);
            }
            foreach (var (q, expected) in new[] { 3, 5, 7, 9 }.Zip(p.Counts))
                Assert.Equal(BigInteger.Parse(expected), selector.Multiplicity(e.Id, q));
        }
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(7)]
    public void CountDistinctSignedCyclicOrbitsIndependently(int q)
    {
        for (var degree = 1; degree <= 4; degree++)
        foreach (var sign in new[] { 1, -1 })
        {
            var modulus = (int)BigInteger.Pow(q, degree) - sign;
            var seen = new HashSet<int>();
            var count = 0;
            for (var i = 0; i < modulus; i++)
            {
                if (seen.Contains(i)) continue;
                var start = seen.Count;
                var x = i;
                for (var j = 0; j < degree; j++)
                {
                    seen.Add(x);
                    seen.Add((modulus - x) % modulus);
                    x = x * q % modulus;
                }
                if (seen.Count - start == 2 * degree) count++;
            }
            Assert.Equal<Rational>(count, ReciprocalFamilySelector.OrbitCount(degree, sign).Evaluate(q));
        }
    }

    [Fact]
    public void RankOneCountsAndExactLargeFieldSupplyDistinguishTheTwoGroups()
    {
        var sp = OrdinaryCharacterSelector.Sp(1);
        var so = OrdinaryCharacterSelector.SOOdd(1);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q + 4, sp.Classes().Items.Aggregate(LaurentPolynomial.Zero, (a, b) => a + b.Multiplicity));
        Assert.Equal(q + 2, so.Classes().Items.Aggregate(LaurentPolynomial.Zero, (a, b) => a + b.Multiplicity));
        var first = sp.Classes(limit: 1).Items.Single();
        Assert.Equal(BigInteger.Zero, sp.Multiplicity(first.Id, 3));
        var size = BigInteger.Pow(3, 101);
        Assert.Equal((size - 3) / 2, sp.Multiplicity(first.Id, size));
        Assert.Throws<ArgumentException>(() => so.Multiplicity(first.Id, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => sp.Multiplicity(first.Id, 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => so.Multiplicity(so.Characters().Items[0].Id, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => ReciprocalFamilySelector.OrbitCount(1, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.Sp(0));
    }

    [Fact]
    public void SOThreeOverThreeHasTheFiveClassSizesOfS4()
    {
        var so = OrdinaryCharacterSelector.SOOdd(1);
        var live = so.Classes().Items.Where(c => so.Multiplicity(c.Id, 3) > 0);
        var sizes = live.Select(c => (so.GroupOrder.Evaluate(3) / c.CentralizerOrder.Evaluate(3)).Numerator);
        Assert.Equal(new BigInteger[] { 1, 3, 6, 6, 8 }, sizes.Order());
    }

    [Fact]
    public void OrthogonalLabelsRetainBothForksAndValidateTheFullTraceOrbit()
    {
        var so = OrdinaryCharacterSelector.SOOdd(2);
        var columns = so.Classes().Items;
        var pair = columns.Single(c => c.Label == "+ 1 − split 11,2");
        Assert.Equal(new[] { "11,2", "2,11" }, pair.Blocks[1].Labels);
        var split = columns.Single(c => c.Label == "+ 1 +2[1]");
        split.ValidateOrbits(3, [new(1, 8)]);
        Assert.Throws<ArgumentException>(() => split.ValidateOrbits(3, [new(1, 4)]));
        Assert.Throws<ArgumentException>(() => split.ValidateOrbits(3, [new(1, 10)]));
        Assert.Throws<ArgumentException>(() => split.ValidateOrbits(3, []));
        var repeated = columns[0];
        repeated.ValidateOrbits(7, [new(1, 6), new(1, 3)]);
        Assert.Throws<ArgumentException>(() => repeated.ValidateOrbits(7, [new(1, 6), new(5, 6)]));
        Assert.Equal(BigInteger.One, so.Multiplicity(repeated.Id, 7));
    }

    [Fact]
    public void SplitPrincipalSeriesOfSLTwoSumsTheTwoWeylConjugates()
    {
        var sp = OrdinaryCharacterSelector.Sp(1);
        var row = sp.Characters(limit: 1).Items.Single();
        var column = sp.Classes(limit: 1).Items.Single();
        var replay = OrdinaryCharacterSelector.Sp(1);
        var (degree, value) = replay.Specialize(row.Id, column.Id, 7,
            new Dictionary<string, Rational> { ["x1"] = new(1, 6) }, [1]);
        Assert.Equal(8, degree);
        var z = Cyclotomic.RootOfUnity(6);
        Assert.Equal(z + z.Conjugate(), value.Constant);
        Assert.Equal(Cyclotomic.Zero, value.RadicalCoefficient);
    }
}
