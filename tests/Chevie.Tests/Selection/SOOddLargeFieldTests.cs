using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SOOddLargeFieldTests
{
    private sealed record Sample(string CharacterId, string ClassId, string FieldSize,
        Dictionary<string, string> Eigenvalues, string[] Character, string Degree, Exact Value);
    private static readonly Sample[] Samples = Read<Sample>("so-odd-large.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesBigFieldSpinorResiduesAndSmallCyclotomicConductors(int index)
    {
        var s = Samples[index];
        var so = OrdinaryCharacterSelector.SOOdd(1);
        var result = so.Specialize(s.CharacterId, s.ClassId, BigInteger.Parse(s.FieldSize),
            s.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value)),
            s.Character.Select(BigInteger.Parse).ToArray());
        Assert.Equal(BigInteger.Parse(s.Degree), result.Degree);
        Assert.Equal(s.Value.Number(), result.Value);
    }

    [Fact]
    public void ChecksLargeFieldSignedReturnsAndKeepsTheConductorBoundSeparate()
    {
        var so = OrdinaryCharacterSelector.SOOdd(1);
        var row = so.Characters(limit: 1).Items.Single();
        var column = so.Classes(limit: 1).Items.Single();
        var q = BigInteger.Pow(3, 100);
        Assert.Throws<ArgumentException>(() => so.Specialize(row.Id, column.Id, q,
            new Dictionary<string, Rational> { ["x1"] = new(1, 7) }, [BigInteger.One]));
        Assert.Throws<ArgumentOutOfRangeException>(() => so.Specialize(row.Id, column.Id, q + 1,
            new Dictionary<string, Rational> { ["x1"] = new(1, 5) }, [BigInteger.One]));
        Assert.Throws<ArgumentOutOfRangeException>(() => so.Specialize(row.Id, column.Id,
            (BigInteger.One << 61) - 1, new Dictionary<string, Rational> { ["x1"] = new(1, 5) }, [BigInteger.One]));
        Assert.Throws<OverflowException>(() => so.Specialize(row.Id, column.Id, q,
            new Dictionary<string, Rational> { ["x1"] = new(1, q - 1) }, [BigInteger.One]));
    }
}
