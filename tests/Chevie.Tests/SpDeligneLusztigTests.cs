using System.Text.Json;

namespace Chevie.Tests;

public class SpDeligneLusztigTests
{
    private sealed record Factor(int Degree, int Sign, int[] Partition);
    private sealed record Block(string Root, int Rank, string UnipotentLabel);
    private sealed record Cycle(int[] Indices, int Sign, string Character, string[] Modulus);
    private sealed record Atom(string Character, string? Orbit, long FieldDegree, int Power, bool Inverted, int? Root);
    private sealed record Term(string[] Coefficient, Atom[] Atoms);
    private sealed record Sample(int Dimension, int[] Word, Factor[] Primary, Block[] SelfDual,
        string TypeName, Cycle[] Torus, Term[] Terms, string[] Trivial);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "sp-deligne-lusztig.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedSignedCyclesAndEveryFormalTerm(int index)
    {
        var s = Samples[index];
        var label = new SpJordanClass(s.Dimension,
            s.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
            s.SelfDual.Select(b => new SpSelfDualBlock(b.Root == "plus" ? 1 : -1, b.Rank, b.UnipotentLabel)).ToArray());
        var names = s.Torus.Select(c => c.Character).ToArray();
        var f = new SpDeligneLusztigExpression(label, s.Word, names);
        Assert.Same(label, f.Class);
        Assert.Equal(s.TypeName, f.Class.TypeName);
        Assert.Equal(names, f.Characters);
        Assert.Equal(s.Torus.Length, f.TorusCycles.Count);
        for (var i = 0; i < s.Torus.Length; i++) Assert.Equal(s.Torus[i].Indices, f.TorusCycles[i]);
        Assert.Equal(s.Torus.Select(c => c.Indices.Length), f.TorusDegrees);
        Assert.Equal(s.Torus.Select(c => c.Sign), f.TorusSigns);
        Assert.Equal(s.Torus.Select(c => Polynomial(c.Modulus)), f.CharacterModuli);
        Assert.Equal(s.Terms.Length, f.Terms.Count);
        for (var i = 0; i < s.Terms.Length; i++)
        {
            var term = s.Terms[i];
            Assert.Equal(Polynomial(term.Coefficient), f.Terms[i].Coefficient);
            Assert.Equal(term.Atoms.Select((a, j) => new SpTorusCharacterAtom(
                a.Character, s.Torus[j].Indices.Length, s.Torus[j].Sign, a.Orbit,
                a.Root.HasValue ? 1 : a.FieldDegree, a.Power, a.Inverted, a.Root)), f.Terms[i].Atoms);
        }
        Assert.Equal(Polynomial(s.Trivial), f.TrivialCharacterValue);
    }

    [Fact]
    public void RationalComponentsGiveDifferentOrdinaryGreenValues()
    {
        var q = LaurentPolynomial.Variable;
        LaurentPolynomial Value(string column) => new SpDeligneLusztigExpression(
            new SpJordanClass(4, [], new SpSelfDualBlock(1, 2, column)), [], ["a", "b"]).TrivialCharacterValue;
        Assert.Equal(3 * q + 1, Value("22(11)"));
        Assert.Equal(q + 1, Value("22(2)"));
    }

    [Fact]
    public void EvenCopiesOfANonsplitTraceRequirePositiveReturn()
    {
        var label = new SpJordanClass(8, [new(2, -1, 1, 1)]);
        var hit = new SpDeligneLusztigExpression(label, [1, 2, 3], ["eta"]);
        var miss = new SpDeligneLusztigExpression(label, [0, 1, 2, 3], ["eta"]);
        Assert.Equal(4, hit.Terms.Count);
        Assert.All(hit.Terms, t => Assert.Equal(LaurentPolynomial.Variable.Pow(2) + 1, t.Coefficient));
        Assert.Empty(miss.Terms);
        Assert.Equal(LaurentPolynomial.Zero, miss.TrivialCharacterValue);
    }

    [Fact]
    public void BudgetCountsDistinctPointsIncludingReciprocals()
    {
        var label = new SpJordanClass(4, [new(1, 1, 2)]);
        Assert.Equal(4, new SpDeligneLusztigExpression(label, [], ["a", "b"], 4).Terms.Count);
        Assert.Throws<InvalidOperationException>(() => new SpDeligneLusztigExpression(label, [], ["a", "b"], 3));
        Assert.Empty(new SpDeligneLusztigExpression(label, [0], ["a", "b"], 1).Terms);
    }

    [Fact]
    public void RepeatedSelfDualEigenvaluesGiveOnePointPerAssignment()
    {
        var label = new SpJordanClass(6, [], new(1, 2, "1111"), new(-1, 1, "11"));
        var f = new SpDeligneLusztigExpression(label, [], ["a", "b", "c"]);
        Assert.Equal(3, f.Terms.Count);
        Assert.Equal(new int?[] { 1, 1, -1 }, f.Terms[0].Atoms.Select(a => a.Root));
        Assert.Equal(new int?[] { 1, -1, 1 }, f.Terms[1].Atoms.Select(a => a.Root));
        Assert.Equal(new int?[] { -1, 1, 1 }, f.Terms[2].Atoms.Select(a => a.Root));
    }

    [Fact]
    public void SnapshotsTheWordAndNamesAndProtectsTheResults()
    {
        int[] word = [0, 1, 2];
        string[] names = ["eta_1"];
        var f = new SpDeligneLusztigExpression(new SpJordanClass(6, [new(3, -1, 1)]), word, names);
        word[0] = 2;
        names[0] = "changed";
        Assert.Equal(new[] { 0, 2, 1 }, f.TorusCycles[0]);
        Assert.Equal("eta_1", f.Characters[0]);
        Assert.Equal("eta_1", f.Terms[0].Atoms[0].Character);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)f.TorusCycles[0])[0] = 2);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)f.TorusSigns)[0] = 1);
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)f.Terms).Clear());
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)f.Terms[0].Atoms).Clear());
    }

    [Fact]
    public void RejectsInvalidWordsCharacterParametersAndBudgets()
    {
        var label = new SpJordanClass(4, [new(2, 1, 1)]);
        Assert.Throws<ArgumentNullException>(() => new SpDeligneLusztigExpression(null!, [], []));
        Assert.Throws<ArgumentNullException>(() => new SpDeligneLusztigExpression(label, null!, []));
        Assert.Throws<ArgumentNullException>(() => new SpDeligneLusztigExpression(label, [], null!));
        Assert.Throws<ArgumentNullException>(() => new SpDeligneLusztigExpression(label, [1], [null!]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpDeligneLusztigExpression(label, [-1], []));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpDeligneLusztigExpression(label, [2], []));
        Assert.Throws<ArgumentException>(() => new SpDeligneLusztigExpression(label, [], ["a"]));
        Assert.Throws<ArgumentException>(() => new SpDeligneLusztigExpression(label, [], ["a", "a"]));
        Assert.Throws<ArgumentException>(() => new SpDeligneLusztigExpression(label, [1], ["_chi"]));
        Assert.Throws<ArgumentException>(() => new SpDeligneLusztigExpression(label, [1], ["a-b"]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpDeligneLusztigExpression(label, [1], ["a"], 0));
    }
}
