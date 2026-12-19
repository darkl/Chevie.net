using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpRegularCharacterTests
{
    private sealed record Term(int Point, string[] Coefficient);
    private sealed record Mark(int Q, string[] Phases, int[] Exponents, bool Valid);
    private sealed record Sample(int Index, int Sign, string[] Degree, Term[] Terms, Mark[] Marks);

    private static readonly Sample[] Samples = Read<Sample>("sp-regular-characters.json");

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesRegularSeriesInOrdinaryArgumentOrder(int index)
    {
        var s = Samples[index];
        Assert.Equal(index, s.Index);
        var input = SpTorusFixture.Samples[index];
        var label = input.Label();
        var names = input.Torus.Select(t => t.Character).ToArray();
        var row = new SpRegularCharacterExpression(label, input.Word, names);
        Assert.Same(label, row.Class);
        Assert.Equal(input.TypeName, row.Class.TypeName);
        Assert.Equal(names, row.DeligneLusztig.Characters);
        Assert.Equal(input.Torus.Select(t => Polynomial(t.Modulus)), row.DeligneLusztig.CharacterModuli);
        Assert.Equal(s.Sign, row.Sign);
        Assert.Equal(Polynomial(s.Degree), row.Degree);
        Assert.Equal(s.Terms.Length, row.Terms.Count);
        for (var i = 0; i < s.Terms.Length; i++)
        {
            Assert.Equal(input.Atoms(s.Terms[i].Point), row.Terms[i].Atoms);
            Assert.Equal(Polynomial(s.Terms[i].Coefficient), row.Terms[i].Coefficient);
        }
        foreach (var mark in s.Marks)
        {
            var phases = mark.Phases.Select(Rational.Parse).ToArray();
            var exponents = mark.Exponents.Select(k => new BigInteger(k)).ToArray();
            if (mark.Valid) row.ValidateParameters(mark.Q, phases, exponents);
            else Assert.Throws<ArgumentException>(() => row.ValidateParameters(mark.Q, phases, exponents));
        }
    }

    [Fact]
    public void NonsplitRankOneHasPositiveDegreeAndKeepsTheCentralMark()
    {
        var label = new SpJordanClass(2, [], new SpSelfDualBlock(-1, 1, "11"));
        var row = new SpRegularCharacterExpression(label, [0], ["eta"]);
        row.ValidateParameters(3, [], [1]);
        Assert.Equal(-1, row.Sign);
        Assert.Equal(LaurentPolynomial.Variable - 1, row.Degree);
        var term = Assert.Single(row.Terms);
        Assert.Equal(row.Degree, term.Coefficient);
        Assert.Equal(-1, Assert.Single(term.Atoms).Root);
        Assert.Equal(-row.Degree, Assert.Single(row.DeligneLusztig.Terms).Coefficient);
    }

    [Fact]
    public void ChecksLargeExponentsAndBothDomainsEvenForAMiss()
    {
        var row = new SpRegularCharacterExpression(new SpJordanClass(4, [new(2, -1, 1)]), [1], ["rho"]);
        Assert.Empty(row.Terms);
        var k = (BigInteger.One << 100) * 24;
        row.ValidateParameters(5, [new(1, 26)], [k + 1]);
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(5, [new(1, 26)], [k + 4]));
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(5, [new(1, 24)], [k + 1]));
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(5, [], [1]));
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(5, [new(1, 26)], []));
        Assert.Throws<ArgumentNullException>(() => row.ValidateParameters(5, null!, [1]));
        Assert.Throws<ArgumentNullException>(() => row.ValidateParameters(5, [new(1, 26)], null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => row.ValidateParameters(4, [new(1, 17)], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => row.ValidateParameters(15, [new(1, 226)], [1]));
    }

    [Fact]
    public void KeepsIndependentNamesAndTheMatchingBudget()
    {
        var label = new SpJordanClass(4, [new(1, 1, 2)]);
        Assert.Throws<ArgumentException>(() => new SpRegularCharacterExpression(label, [], ["a", "a"]));
        Assert.Throws<InvalidOperationException>(() => new SpRegularCharacterExpression(label, [], ["a", "b"], 3));
        string[] names = ["a", "b"];
        var row = new SpRegularCharacterExpression(label, [], names, 4);
        names[0] = "renamed";
        Assert.Equal("a", row.Terms[0].Atoms[0].Character);
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)row.Terms).Clear());
    }
}
