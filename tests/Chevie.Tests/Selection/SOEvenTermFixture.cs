using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

internal static class SOEvenTermFixture
{
    internal sealed record Power(string Orbit, string[] Exponent);
    internal sealed record Term(string[] Coefficient, SpTorusFixture.Power[][] Arguments, Power[] Powers);

    internal static void Check(IEnumerable<Term> expected, IReadOnlyList<SOEvenCharacterTerm> actual)
    {
        Assert.Equal(expected.Count(), actual.Count);
        foreach (var (a, b) in expected.Zip(actual))
        {
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient);
            Assert.False(b.QuadraticMinusOne);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) Assert.Equal(x.Select(p => p.Value()), y);
            Assert.Equal(a.Powers.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))), b.QuadraticPowers);
        }
    }
}
