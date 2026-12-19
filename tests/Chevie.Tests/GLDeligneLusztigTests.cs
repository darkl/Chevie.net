using System.Text.Json;

namespace Chevie.Tests;

public class GLDeligneLusztigTests
{
    private sealed record Factor(string Eigenvalue, int Degree, int[] Partition);
    private sealed record Atom(string Character, int TorusDegree, string Orbit, int OrbitDegree, int Power);
    private sealed record Term(string[] Coefficient, Atom[] Atoms);
    private sealed record Sample(int N, int[] Word, string[] Characters, Factor[] Primary,
        int[][] TorusCycles, int[] TorusDegrees, Term[] Terms, string[] Trivial);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gl-deligne-lusztig.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedTermsAndIndependentTrivialCharacter(int index)
    {
        var s = Samples[index];
        var label = new GLJordanClass(s.N,
            s.Primary.Select(p => new GLPrimary(p.Eigenvalue, p.Degree, p.Partition)).ToArray());
        var expression = new GLDeligneLusztigExpression(label, s.Word, s.Characters);
        Assert.Same(label, expression.Class);
        Assert.Equal(s.Characters, expression.Characters);
        Assert.Equal(s.TorusDegrees, expression.TorusDegrees);
        Assert.Equal(s.TorusCycles.Length, expression.TorusCycles.Count);
        for (var i = 0; i < s.TorusCycles.Length; i++)
            Assert.Equal(s.TorusCycles[i], expression.TorusCycles[i]);
        Assert.Equal(s.Terms.Length, expression.Terms.Count);
        for (var i = 0; i < s.Terms.Length; i++)
        {
            var expected = s.Terms[i];
            var actual = expression.Terms[i];
            Assert.Equal(new LaurentPolynomial(expected.Coefficient.Select(Rational.Parse)), actual.Coefficient);
            Assert.Equal(expected.Atoms, actual.Atoms.Select(a =>
                new Atom(a.Character, a.TorusDegree, a.Orbit, a.OrbitDegree, a.FrobeniusPower)));
        }
        Assert.Equal(new LaurentPolynomial(s.Trivial.Select(Rational.Parse)), expression.TrivialCharacterValue);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void TrivialCharacterRecoversTheEntireGreenTable(int n)
    {
        var green = GreenTable.GL(n);
        for (var i = 0; i < green.RowNames.Count; i++)
        {
            int[] cycles = n == 1 ? [1] : green.RowPartitions[i].ToArray();
            var word = new List<int>();
            var start = 0;
            foreach (var length in cycles)
            {
                word.AddRange(Enumerable.Range(start, length - 1));
                start += length;
            }
            var characters = cycles.Select((_, j) => $"theta{j}").ToArray();
            for (var j = 0; j < green.ColumnNames.Count; j++)
            {
                int[] blocks = n == 1 ? [1] : green.ColumnPartitions[j].ToArray();
                var label = new GLJordanClass(n, new GLPrimary("a", 1, blocks));
                var expression = new GLDeligneLusztigExpression(label, word, characters);
                Assert.Equal(green[i, j], expression.TrivialCharacterValue);
            }
        }
    }

    [Fact]
    public void TorusMissKeepsTheClassAndCharacterOrder()
    {
        var label = new GLJordanClass(3, new GLPrimary("x", 3, 1));
        var expression = new GLDeligneLusztigExpression(label, [1], ["beta", "alpha"]);
        Assert.Empty(expression.Terms);
        Assert.Equal(LaurentPolynomial.Zero, expression.TrivialCharacterValue);
        Assert.Equal(new[] { "beta", "alpha" }, expression.Characters);
        Assert.Same(label, expression.Class);
    }

    [Fact]
    public void EqualCharacterNamesStillOccupyDistinctCyclePositions()
    {
        var label = new GLJordanClass(4, new GLPrimary("z", 2, 1), new GLPrimary("a", 2, 1));
        var expression = new GLDeligneLusztigExpression(label, [0, 2], ["eta", "eta"], maximumTerms: 8);
        Assert.Equal(8, expression.Terms.Count);
        Assert.Equal(new[] { "z", "a" }, expression.Terms[0].Atoms.Select(a => a.Orbit));
        Assert.Equal(new[] { "a", "z" }, expression.Terms[4].Atoms.Select(a => a.Orbit));
        Assert.Throws<InvalidOperationException>(() =>
            new GLDeligneLusztigExpression(label, [0, 2], ["eta", "eta"], maximumTerms: 7));
    }

    [Fact]
    public void SnapshotsTheTorusAndProtectsTheTerms()
    {
        var label = new GLJordanClass(3, new GLPrimary("b", 2, 1), new GLPrimary("a", 1, 1));
        int[] word = [1];
        string[] characters = ["eta", "psi"];
        var expression = new GLDeligneLusztigExpression(label, word, characters);
        word[0] = 0;
        characters[1] = "changed";
        Assert.Equal(new[] { 1, 2 }, expression.TorusCycles[1]);
        Assert.Equal("psi", expression.Characters[1]);
        Assert.Equal("psi", expression.Terms[1].Atoms[1].Character);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)expression.TorusCycles[1])[0] = 2);
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)expression.Terms).Clear());
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)expression.Terms[0].Atoms).Clear());
    }

    [Fact]
    public void RejectsInvalidWordsCharacterListsAndBudgets()
    {
        var label = new GLJordanClass(2, new GLPrimary("x", 2, 1));
        Assert.Throws<ArgumentNullException>(() => new GLDeligneLusztigExpression(null!, [], []));
        Assert.Throws<ArgumentNullException>(() => new GLDeligneLusztigExpression(label, null!, []));
        Assert.Throws<ArgumentNullException>(() => new GLDeligneLusztigExpression(label, [], null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GLDeligneLusztigExpression(label, [-1], ["x"]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GLDeligneLusztigExpression(label, [1], ["x"]));
        Assert.Throws<ArgumentException>(() => new GLDeligneLusztigExpression(label, [0], ["x", "y"]));
        Assert.Throws<ArgumentException>(() => new GLDeligneLusztigExpression(label, [], ["x"]));
        Assert.Throws<ArgumentException>(() => new GLDeligneLusztigExpression(label, [0], [" "]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GLDeligneLusztigExpression(label, [0], ["x"], 0));
    }
}
