using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SOEvenCharacterTests
{
    private sealed record Core(int Rank, string Form, int CharacterIndex, bool Degenerate);
    private sealed record Symbols(int[][] Positive, int[][] Negative);
    private sealed record Cycle(int Length, int Sign, int Factor, int RelativeLength);
    private sealed record Piece(string Coefficient, int Height, int[] Defects, bool Reverse, Cycle[] Cycles);
    private sealed record Row(int Index, string Label, SpTorusFixture.Factor[] Slots, Core? Positive, Core? Negative,
        Symbols Symbols, bool Spinor, string? Orientation, string? Constituent, string[] Degree, string[] Multiplicity,
        JsonElement[][] Capacities, string[] Counts, Piece[]? Expansion);
    private sealed record Catalog(int Dimension, int Witt, Row[] Entries);
    private static readonly Catalog[] Samples = Read<Catalog>("so-even-characters.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void PreservesOrderedDualSymbolsComponentsDegreesAndExactCounts(int index)
    {
        var s = Samples[index];
        var catalog = new SOEvenCharacterCatalog(s.Dimension, s.Witt);
        var page = catalog.Characters(limit: s.Entries.Length);
        Assert.Null(page.NextOffset);
        Assert.Equal(s.Entries.Length, page.Items.Count);
        Assert.Equal(page.Items.Count, page.Items.Select(r => r.Id).Distinct().Count());
        var squareSum = LaurentPolynomial.Zero;
        foreach (var (e, r) in s.Entries.Zip(page.Items))
        {
            Assert.Equal(e.Label, r.Label);
            CheckCore(e.Positive, r.Positive);
            CheckCore(e.Negative, r.Negative);
            Assert.Equal(e.Symbols.Positive[0], r.PositiveSymbol.Upper);
            Assert.Equal(e.Symbols.Positive[1], r.PositiveSymbol.Lower);
            Assert.Equal(e.Symbols.Negative[0], r.NegativeSymbol.Upper);
            Assert.Equal(e.Symbols.Negative[1], r.NegativeSymbol.Lower);
            Assert.Equal(e.Positive != null && e.Negative != null ? 2 : 1, r.ComponentGroupOrder);
            Assert.Equal(e.Slots.Length, r.Factors.Count);
            foreach (var (slot, factor) in e.Slots.Zip(r.Factors))
            {
                Assert.Equal((slot.Degree, slot.Sign), (factor.Degree, factor.Sign));
                Assert.Equal(slot.Partition, factor.Partition);
            }
            Assert.Equal(Enumerable.Range(1, r.Factors.Count).Select(i => "k" + i), r.Factors.Select(f => f.Character));
            Assert.Equal(e.Spinor, r.SpinorTwist);
            Assert.Equal(e.Orientation, r.Orientation?.ToString().ToLowerInvariant());
            Assert.Equal<int?>(e.Constituent switch { "+" => 0, "-" => 1, _ => null }, r.Constituent);
            Assert.Equal(e.Constituent == null ? 1 : 2, r.ConnectedLabelStabilizerOrder);
            Assert.Equal(Polynomial(e.Degree), r.Degree);
            Assert.Equal(Polynomial(e.Multiplicity), r.Multiplicity);
            Assert.Equal(e.Capacities.Length, r.Capacities.Count);
            foreach (var (a, b) in e.Capacities.Zip(r.Capacities))
            {
                Assert.Equal((a[0].GetInt32(), a[1].GetInt32(), a[2].GetInt32()), (b.Degree, b.Sign, b.Required));
                Assert.Equal(Polynomial(a[3].Deserialize<string[]>()!), b.Available);
            }
            foreach (var (q, count) in new[] { 3, 5, 9 }.Zip(e.Counts))
                Assert.Equal(BigInteger.Parse(count), catalog.Multiplicity(r.Id, q));
            squareSum += r.Multiplicity * r.Degree.Pow(2);
        }
        Assert.Equal(catalog.GroupOrder, squareSum);
        var classes = new SOEvenClassCatalog(s.Dimension, s.Witt).Classes(limit: s.Entries.Length).Items;
        Assert.Equal(classes.Aggregate(LaurentPolynomial.Zero, (a, c) => a + c.ClassMultiplicity),
            page.Items.Aggregate(LaurentPolynomial.Zero, (a, r) => a + r.Multiplicity));
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesEveryRecordedNormalizedFourierJordanTerm(int index)
    {
        var s = Samples[index];
        var catalog = new SOEvenCharacterCatalog(s.Dimension, s.Witt);
        var rows = catalog.Characters(limit: s.Entries.Length).Items;
        foreach (var e in s.Entries.Where(e => e.Expansion != null))
        {
            var r = rows[e.Index];
            var actual = r.Expansion;
            Assert.Equal(e.Expansion!.Length, actual.Count);
            foreach (var (a, b) in e.Expansion.Zip(actual))
            {
                Assert.True(Rational.Parse(a.Coefficient) == b.Coefficient,
                    $"SO{s.Dimension}({s.Witt}) row {e.Index} {r.Label}, term {Array.IndexOf(e.Expansion, a)} expected {a.Coefficient}, actual {b.Coefficient}");
                Assert.Equal(a.Height, b.Height);
                Assert.Equal(a.Defects, b.Defects);
                Assert.Equal(a.Reverse, b.ReverseOrthogonalFrame);
                Assert.Equal(a.Cycles.Select(c => new SOEvenExpansionCycle(c.Length, c.Sign, c.Factor, c.RelativeLength)), b.Cycles);
            }
            Assert.Same(actual, r.Expansion);
        }
    }

    private static void CheckCore(Core? expected, SOEvenFixedCharacter? actual)
    {
        if (expected == null) { Assert.Null(actual); return; }
        Assert.NotNull(actual);
        Assert.Equal((expected.Rank, expected.Form == "split" ? 1 : -1, expected.CharacterIndex, expected.Degenerate),
            (actual.Rank, actual.WittSign, actual.CharacterIndex, actual.IsDegenerate));
    }
}
