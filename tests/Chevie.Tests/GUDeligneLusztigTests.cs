using System.Text.Json;

namespace Chevie.Tests;

public class GUDeligneLusztigTests
{
    private sealed record Factor(string Orbit, int Degree, int[] Partition);
    private sealed record Atom(string Character, int TorusDegree, string Orbit, int OrbitDegree, int Power, bool Inverted);
    private sealed record Term(string[] Coefficient, Atom[] Atoms);
    private sealed record Sample(int N, int[] Word, string[] Characters, Factor[] Primary, int[][] TorusCycles,
        string[][] Moduli, Term[] Terms, string[] Trivial, string[] Decomposition);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gu-deligne-lusztig.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesSignedCyclesOrderedAtomsAndIndependentTrivialDecomposition(int index)
    {
        var s = Samples[index];
        var label = new GUJordanClass(s.N,
            s.Primary.Select(p => new GUPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var expression = new GUDeligneLusztigExpression(label, s.Word, s.Characters);
        Assert.Same(label, expression.Class);
        Assert.Equal(s.Characters, expression.Characters);
        Assert.Equal(s.TorusCycles.Select(c => c.Length), expression.TorusDegrees);
        Assert.Equal(s.Moduli.Select(Polynomial), expression.CharacterModuli);
        Assert.Equal(s.TorusCycles.Length, expression.TorusCycles.Count);
        for (var i = 0; i < s.TorusCycles.Length; i++)
            Assert.Equal(s.TorusCycles[i], expression.TorusCycles[i]);
        Assert.Equal(s.Terms.Length, expression.Terms.Count);
        for (var i = 0; i < s.Terms.Length; i++)
        {
            var expected = s.Terms[i];
            var actual = expression.Terms[i];
            Assert.Equal(Polynomial(expected.Coefficient), actual.Coefficient);
            Assert.Equal(expected.Atoms, actual.Atoms.Select(a =>
                new Atom(a.Character, a.TorusDegree, a.Orbit, a.OrbitDegree, a.FrobeniusPower, a.Inverted)));
        }
        Assert.Equal(Polynomial(s.Trivial), expression.TrivialCharacterValue);

        var column = UnipotentValues.GUOnClass(label);
        Assert.Equal(s.Decomposition.Length, column.RowNames.Count);
        var value = LaurentPolynomial.Zero;
        for (var i = 0; i < s.Decomposition.Length; i++)
            value += column[i] * Rational.Parse(s.Decomposition[i]);
        Assert.Equal(value, expression.TrivialCharacterValue);
    }

    [Fact]
    public void SignedPhasesInterleaveWithAssignmentsInPrimaryOrder()
    {
        var label = new GUJordanClass(4, new GUPrimary("z", 2, 1), new GUPrimary("a", 2, 1));
        var f = new GUDeligneLusztigExpression(label, [], ["eta", "psi"], maximumTerms: 8);
        Assert.Equal(8, f.Terms.Count);
        Assert.Equal(new GUTorusCharacterAtom("eta", 2, "z", 2, 1), f.Terms[2].Atoms[0]);
        Assert.True(f.Terms[2].Atoms[0].Inverted);
        Assert.Equal("a", f.Terms[4].Atoms[0].Orbit);
        Assert.Throws<InvalidOperationException>(() =>
            new GUDeligneLusztigExpression(label, [], ["eta", "psi"], maximumTerms: 7));
    }

    [Fact]
    public void AValidClassCanMissTheTorus()
    {
        var label = new GUJordanClass(4, new GUPrimary("x", 2, 2));
        var f = new GUDeligneLusztigExpression(label, [0, 1], ["beta", "alpha"]);
        Assert.Equal(new[] { 3, 1 }, f.TorusDegrees);
        Assert.Equal(new Rational(2), label.ClassMultiplicity.Evaluate(3));
        Assert.Empty(f.Terms);
        Assert.Equal(LaurentPolynomial.Zero, f.TrivialCharacterValue);
        Assert.Equal(new[] { "beta", "alpha" }, f.Characters);
    }

    [Fact]
    public void SnapshotsTheWordAndCharacterCoordinates()
    {
        var label = new GUJordanClass(5, new GUPrimary("x", 2, 1), new GUPrimary("y", 3, 1));
        int[] word = [1];
        string[] characters = ["eta", "psi"];
        var f = new GUDeligneLusztigExpression(label, word, characters);
        word[0] = 0;
        characters[1] = "changed";
        Assert.Equal(new[] { 1, 2, 3 }, f.TorusCycles[1]);
        Assert.Equal("psi", f.Characters[1]);
        Assert.Equal("psi", f.Terms[1].Atoms[1].Character);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)f.TorusCycles[1])[0] = 2);
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)f.CharacterModuli).Clear());
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)f.Terms).Clear());
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)f.Terms[0].Atoms).Clear());
    }

    [Fact]
    public void RejectsInvalidWordsParametersAndBudgets()
    {
        var label = new GUJordanClass(2, new GUPrimary("x", 2, 1));
        Assert.Throws<ArgumentNullException>(() => new GUDeligneLusztigExpression(null!, [], []));
        Assert.Throws<ArgumentNullException>(() => new GUDeligneLusztigExpression(label, null!, []));
        Assert.Throws<ArgumentNullException>(() => new GUDeligneLusztigExpression(label, [], null!));
        Assert.Throws<ArgumentNullException>(() => new GUDeligneLusztigExpression(label, [], [null!]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GUDeligneLusztigExpression(label, [-1], ["x"]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GUDeligneLusztigExpression(label, [1], ["x"]));
        Assert.Throws<ArgumentException>(() => new GUDeligneLusztigExpression(label, [0], ["x"]));
        Assert.Throws<ArgumentException>(() => new GUDeligneLusztigExpression(label, [0], ["x", "x"]));
        Assert.Throws<ArgumentException>(() => new GUDeligneLusztigExpression(label, [], ["x-y"]));
        Assert.Throws<ArgumentException>(() => new GUDeligneLusztigExpression(label, [], ["_x"]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GUDeligneLusztigExpression(label, [], ["x"], 0));
    }
}
