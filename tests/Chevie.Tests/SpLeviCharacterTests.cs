using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpLeviCharacterTests
{
    private sealed record Factor(string Character, int Degree, int Sign, int[] Partition, string[] Modulus);
    private sealed record Power(string? Orbit, long FieldDegree, int Frobenius, int? Root, int? From, int? To,
        bool Inverted, int Exponent);
    private sealed record Term(string[] Coefficient, Power[][] Arguments);
    private sealed record Residual(int Rank, int CharacterIndex, string RowName);
    private sealed record Sample(int Dimension, SpTorusFixture.Factor[] Primary, SpTorusFixture.Block[] SelfDual,
        string TypeName, Factor[] Factors, int Sign, string[] Degree, Term[] Terms,
        SpTorusFixture.Mark[] Marks, Residual? Residual);

    private static readonly Sample[] Samples = Read<Sample>("sp-levi-characters.json");
    private static readonly Sample[] Uniform = Read<Sample>("sp-uniform-residual.json");
    private static readonly Sample[] Nonuniform = Read<Sample>("sp-nonuniform-residual.json");

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));
    public static TheoryData<int> UniformCases => new(Enumerable.Range(0, Uniform.Length));
    public static TheoryData<int> NonuniformCases => new(Enumerable.Range(0, Nonuniform.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedLeviArgumentsAndEveryCoefficient(int index) => Check(Samples[index], null);

    [Theory]
    [MemberData(nameof(UniformCases))]
    public void MatchesOrderedUniformResidualRows(int index)
    {
        var sample = Uniform[index];
        var expected = Assert.IsType<Residual>(sample.Residual);
        var residual = new SpUniformResidual(expected.Rank, expected.CharacterIndex);
        Assert.Equal(expected.RowName, residual.RowName);
        Check(sample, residual);
    }

    [Theory]
    [MemberData(nameof(NonuniformCases))]
    public void MatchesOrderedNonuniformResidualRows(int index)
    {
        var sample = Nonuniform[index];
        var expected = Assert.IsType<Residual>(sample.Residual);
        var residual = new SpResidualCharacter(expected.Rank, expected.CharacterIndex);
        Assert.False(residual.IsUniform);
        Assert.Equal(expected.RowName, residual.RowName);
        Check(sample, residual);
    }

    private static void Check(Sample s, SpResidualCharacter? residual)
    {
        var label = SpTorusFixture.ClassOf(s.Dimension, s.Primary, s.SelfDual);
        var factors = s.Factors.Select(f => new SpCharacterFactor(f.Character, f.Degree, f.Sign, f.Partition)).ToArray();
        var row = residual is null ? new SpLeviCharacterExpression(label, factors)
            : new SpLeviCharacterExpression(label, residual, factors);
        Assert.Same(residual, row.ResidualCharacter);
        Assert.Same(residual as SpUniformResidual, row.Residual);
        Assert.Same(label, row.Class);
        Assert.Equal(s.TypeName, row.Class.TypeName);
        Assert.Equal(s.Factors.Select(f => f.Character), row.Factors.Select(f => f.Character));
        for (var i = 0; i < s.Factors.Length; i++)
        {
            Assert.Equal(s.Factors[i].Partition, row.Factors[i].Partition);
            Assert.Equal(Polynomial(s.Factors[i].Modulus), row.Factors[i].Modulus);
        }
        Assert.Equal(s.Sign, row.Sign);
        Assert.Equal(Polynomial(s.Degree), row.Degree);
        Assert.Equal(s.Terms.Length, row.Terms.Count);
        for (var i = 0; i < s.Terms.Length; i++)
        {
            var term = row.Terms[i];
            Assert.Equal(Polynomial(s.Terms[i].Coefficient), term.Coefficient);
            Assert.Equal(s.Factors.Length, term.Arguments.Count);
            for (var j = 0; j < s.Factors.Length; j++)
                Assert.Equal(s.Terms[i].Arguments[j].Select(a => new SpDeterminantPower(a.Orbit,
                    a.FieldDegree, a.Frobenius, a.Root, a.From, a.To, a.Inverted, a.Exponent)), term.Arguments[j]);
        }
        foreach (var mark in s.Marks) mark.Check(row.ValidateParameters);
    }

    private sealed record DomainRow(string RowName, bool Uniform);

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void AcceptsExactlyTheSingletonFourierFamiliesInCatalogOrder(int rank)
    {
        var catalog = Read<DomainRow[]>("sp-residual-domain.json")[rank - 1];
        for (var i = 0; i < catalog.Length; i++)
        {
            var character = new SpResidualCharacter(rank, i);
            Assert.Equal(catalog[i].Uniform, character.IsUniform);
            Assert.Equal(catalog[i].RowName, character.RowName);
            if (catalog[i].Uniform)
            {
                var residual = new SpUniformResidual(rank, i);
                Assert.Equal(catalog[i].RowName, residual.RowName);
                Assert.Equal(i, residual.CharacterIndex);
                Assert.Equal(rank, residual.Rank);
            }
            else Assert.Throws<NotSupportedException>(() => new SpUniformResidual(rank, i));
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpUniformResidual(rank, catalog.Length));
    }

    [Fact]
    public void PairedLocalTracesDistinguishRationalComponentsWithIdenticalUniformTerms()
    {
        var residual = new SpResidualCharacter(2, 5);
        SpLeviCharacterExpression Value(string minus) => new(
            new SpJordanClass(6, [new(1, 1, 1)], new(1, 1, "2(11)"), new(-1, 1, minus)),
            residual, [new("eta", 1, 1, 1)]);
        var same = Value("2(11)");
        var opposite = Value("2(2)");
        Assert.Equal(same.Degree, opposite.Degree);
        Assert.Equal(2, same.Terms.Count);
        Assert.Equal(2, opposite.Terms.Count);
        var q = LaurentPolynomial.Variable;
        for (var i = 0; i < 2; i++)
        {
            Assert.Equal(same.Terms[i].Arguments[0], opposite.Terms[i].Arguments[0]);
            Assert.Equal(q - 1, 2 * same.Terms[i].Coefficient);
            Assert.Equal(-q - 1, 2 * opposite.Terms[i].Coefficient);
        }
    }

    [Fact]
    public void GeneralResidualSelectionValidatesTheFullRowIndexRankAndBudget()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpResidualCharacter(0, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpResidualCharacter(2, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpResidualCharacter(2, 6));
        var row = new SpResidualCharacter(2, 5);
        var label = new SpJordanClass(6, [new(1, 1, 1)], new(1, 1, "2(11)"), new(-1, 1, "2(2)"));
        Assert.Throws<ArgumentException>(() => new SpLeviCharacterExpression(label, row, []));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            new SpLeviCharacterExpression(label, new SpResidualCharacter(4, 0), []));
        Assert.Throws<InvalidOperationException>(() =>
            new SpLeviCharacterExpression(label, row, [new("eta", 1, 1, 1)], 1));
    }

    [Fact]
    public void ChecksResidualRankRowAndBudgetAndLeavesTheTrivialSlotsUnmarked()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpUniformResidual(0, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpUniformResidual(1, -1));
        var label = new SpJordanClass(4, [new(1, -1, 1)], new SpSelfDualBlock(1, 1, "11"));
        var residual = new SpUniformResidual(1, 0);
        Assert.Throws<ArgumentException>(() => new SpLeviCharacterExpression(label, residual, []));
        Assert.Throws<ArgumentException>(() => new SpLeviCharacterExpression(label, residual, [new("eta", 1, -1, 2)]));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            new SpLeviCharacterExpression(label, new SpUniformResidual(3, 1), []));
        Assert.Throws<InvalidOperationException>(() =>
            new SpLeviCharacterExpression(label, residual, [new("eta", 1, -1, 1)], 1));
        var row = new SpLeviCharacterExpression(label, residual, [new("eta", 1, -1, 1)]);
        Assert.Same(residual, row.Residual);
        row.ValidateParameters(3, [new(1, 4)], [1]);
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(3, [new(1, 4)], [1, 0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => row.ValidateParameters(4, [new(1, 5)], [1]));
        Assert.All(row.Terms, term => Assert.Single(term.Arguments));
    }

    [Fact]
    public void PureUniformRowsAgreeWithTheUnipotentColumnAndHaveNoArguments()
    {
        var label = new SpJordanClass(6, [new(1, -1, 1)], new(1, 1, "2(11)"), new(-1, 1, "2(2)"));
        var column = UnipotentValues.SpOnClass(label);
        foreach (var index in new[] { 1, 3, 5, 8 })
        {
            var row = new SpLeviCharacterExpression(label, new SpUniformResidual(3, index), []);
            Assert.Equal(column.RowNames[index], row.Residual!.RowName);
            Assert.Equal(1, row.Sign);
            row.ValidateParameters(3, [new(1, 4)], []);
            if (column[index].IsZero) Assert.Empty(row.Terms);
            else
            {
                var term = Assert.Single(row.Terms);
                Assert.Empty(term.Arguments);
                Assert.Equal(column[index], term.Coefficient);
            }
        }
    }

    [Fact]
    public void ClassPhasesAndDualExponentsHaveIndependentOrders()
    {
        var label = new SpJordanClass(8, [new(1, -1, 2), new(1, 1, 2)]);
        var row = new SpLeviCharacterExpression(label,
            [new("zeta", 1, -1, 2), new("alpha", 1, 1, 1, 1)]);
        Assert.Equal(new[] { 1, -1 }, label.Primary.Select(p => p.Block.Sign));
        Assert.Equal(new[] { -1, 1 }, row.Factors.Select(f => f.Sign));

        // At q = 5 the exponent 2 is regular modulo 6 and self-inverse modulo 4.
        row.ValidateParameters(5, [new(1, 4), new(1, 6)], [2, 1]);
        Assert.Throws<ArgumentException>("phases", () =>
            row.ValidateParameters(5, [new(1, 6), new(1, 4)], [2, 1]));
        Assert.Throws<ArgumentException>("exponents", () =>
            row.ValidateParameters(5, [new(1, 4), new(1, 6)], [1, 2]));
    }

    public static TheoryData<int> RegularCases => new(Enumerable.Range(0, SpTorusFixture.Samples.Length));

    [Theory]
    [MemberData(nameof(RegularCases))]
    public void MultiplicityOneRecoversTheRegularSignedTorus(int index)
    {
        var input = SpTorusFixture.Samples[index];
        var label = input.Label();
        var regular = new SpRegularCharacterExpression(label, input.Word, input.Torus.Select(t => t.Character).ToArray());
        var levi = new SpLeviCharacterExpression(label,
            input.Torus.Select(t => new SpCharacterFactor(t.Character, t.Indices.Length, t.Sign, 1)).ToArray());
        Assert.Equal(regular.Degree, levi.Degree);
        Assert.Equal(regular.Sign, levi.Sign);
        Assert.Equal(regular.Terms.Count, levi.Terms.Count);
        for (var i = 0; i < regular.Terms.Count; i++)
        {
            Assert.Equal(regular.Terms[i].Coefficient, levi.Terms[i].Coefficient);
            Assert.Equal(regular.Terms[i].Atoms.Select(a => new SpDeterminantPower(a.Orbit, a.FieldDegree,
                a.FrobeniusPower, a.Root, null, null, false, a.Inverted ? -1 : 1)),
                levi.Terms[i].Arguments.Select(a => Assert.Single(a)));
        }
    }

    [Fact]
    public void ValidatesRankFactorsAndLimitsBeforeReturningAValue()
    {
        var label = new SpJordanClass(4, [new(1, 1, 2)]);
        Assert.Throws<ArgumentException>(() => new SpCharacterFactor("bad name", 1, 1, 2));
        Assert.Throws<ArgumentException>(() => new SpCharacterFactor("a", 1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpCharacterFactor("a", 1, 0, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpCharacterFactor("a", 0, 1, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpCharacterFactor("a", 1, 1, 0));
        Assert.Throws<ArgumentException>(() => new SpLeviCharacterExpression(label, [new("a", 1, 1, 1)]));
        Assert.Throws<ArgumentException>(() => new SpLeviCharacterExpression(label,
            [new("a", 1, 1, 1), new("a", 1, -1, 1)]));
        Assert.Throws<ArgumentNullException>(() => new SpLeviCharacterExpression(label, [null!]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpLeviCharacterExpression(label, [new("a", 1, 1, 2)], 0));
        // Two cycle choices, up to four matched points and five determinant tuples.
        foreach (var limit in new[] { 1, 3, 4 })
            Assert.Throws<InvalidOperationException>(() => new SpLeviCharacterExpression(label, [new("a", 1, 1, 2)], limit));
        Assert.Equal(5, new SpLeviCharacterExpression(label, [new("a", 1, 1, 2)], 5).Terms.Count);
    }

    [Fact]
    public void CombinedLimitIncludesResidualChoicesEvenWhenTheClassIsMissed()
    {
        var label = new SpJordanClass(10, [new(5, -1, 1)]);
        SpCharacterFactor[] factors = [new("alpha", 1, 1, 2), new("eta", 1, -1, 2)];
        var residual = new SpUniformResidual(1, 0);
        // Each of the three factors has two cycle choices. None can match degree five.
        Assert.Throws<InvalidOperationException>(() => new SpLeviCharacterExpression(label, residual, factors, 7));
        Assert.Empty(new SpLeviCharacterExpression(label, residual, factors, 8).Terms);
    }

    [Fact]
    public void SnapshotsAndNormalizesPartitionsAndRejectsShortDualOrbits()
    {
        int[] parts = [1, 2];
        SpCharacterFactor[] factors = [new("psi", 2, -1, parts)];
        var label = new SpJordanClass(12, [new(2, -1, 2, 1)]);
        var row = new SpLeviCharacterExpression(label, factors);
        parts[0] = 7;
        factors[0] = new("other", 1, 1, 6);
        Assert.Equal("psi", row.Factors[0].Character);
        Assert.Equal(new[] { 2, 1 }, row.Factors[0].Partition);
        row.ValidateParameters(5, [new(1, 26)], [1]);
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(5, [new(1, 26)], [13]));
        Assert.Throws<ArgumentOutOfRangeException>(() => row.ValidateParameters(4, [new(1, 17)], [1]));
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)row.Terms[0].Arguments[0]).Clear());
    }
}
