using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class DeterminantExpressionTests
{
    private sealed record Group(string Kind, int Dimension, int FieldIndex, string? Form, int KernelOrder,
        string[]? KernelCoordinates, int[][]? Frobenius);
    private sealed record Monomial(int TwicePower, Exact Coefficient);
    private sealed record Coordinate(int Degree, int SourceCoordinate, int FrobeniusPower, int Power, string Shift);
    private sealed record Term(int Order, Monomial[] Coefficient, Coordinate[] Coordinates, DeterminantNormPower[][] Arguments);
    private sealed record Condition(int Residue, int Modulus, GaussResidue[] Alternatives);
    private sealed record Branch(Condition? Condition, Term[] Terms);
    private sealed record Central(int[]? Weight, string[]? Torus, int? Extension);
    private sealed record Value(Exact A, Exact B, string Radicand);
    private sealed record Point(int FieldSize, int[] Character, int[] ClassCoordinates, Central? Central,
        Monomial[] Polynomial, Value Value);
    private sealed record Sample(Group Group, string CharacterId, string ClassId, Monomial[] Degree,
        int Origin, int OriginPower, int AdditiveCharacterSquareClass, Monomial[] ScalarModulus,
        int[] ScalarCoefficients, Monomial[] ScalarDiscrepancy, int[] ClassCoefficients,
        Branch[] Cases, Point[] Values);
    private static readonly Sample[] Samples = Read<Sample>("determinant-expressions.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static DeterminantFamilySelector Open(Group g)
    {
        var branches = g.Kind == "type-a"
            ? OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAForm>(g.Form!, true), g.Dimension,
                g.KernelOrder, g.KernelCoordinates?.Select(x => BigInteger.Parse(x)).ToArray(), g.Frobenius)
            : OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAGroup>(g.Kind, true), g.Dimension);
        return OrdinaryCharacterSelector.TypeA(branches.Single(b => b.FieldIndex == g.FieldIndex));
    }

    private static void Compare(Monomial[] expected, CyclotomicHalfPolynomial actual)
    {
        Assert.Equal(expected.Select(c => c.TwicePower), actual.Coefficients.Keys);
        foreach (var e in expected) Assert.Equal(e.Coefficient.Number(), actual.Coefficients[e.TwicePower]);
    }

    private static LaurentPolynomial RationalPolynomial(Monomial[] terms) =>
        terms.Aggregate(LaurentPolynomial.Zero, (sum, term) => sum +
            new LaurentPolynomial([term.Coefficient.Number().RationalValue], term.TwicePower / 2));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedTermsAndResolvedPhasePolynomialsMatchTheSelector(int index)
    {
        var e = Samples[index];
        var picker = Open(e.Group);
        var expression = picker.Expression(e.CharacterId, e.ClassId, e.OriginPower, e.AdditiveCharacterSquareClass);
        Assert.Equal(e.Origin, expression.OriginPower);
        Assert.Equal(e.AdditiveCharacterSquareClass, expression.AdditiveCharacterSquareClass);
        Assert.Equal(RationalPolynomial(e.Degree), expression.Degree);
        var factor = expression.CentralFactor;
        Assert.Equal(RationalPolynomial(e.ScalarModulus), factor.ScalarModulus);
        Assert.Equal(RationalPolynomial(e.ScalarDiscrepancy), factor.ScalarDiscrepancy);
        Assert.Equal(e.ScalarCoefficients, factor.ScalarCoefficients);
        Assert.Equal(e.ClassCoefficients, factor.ClassCoefficients);
        Assert.Equal(e.Cases.Length, expression.Cases.Count);
        foreach (var (expected, actual) in e.Cases.Zip(expression.Cases))
        {
            Assert.Equal(expected.Condition?.Residue, actual.FieldResidue);
            Assert.Equal(expected.Condition?.Alternatives ?? [], actual.Alternatives);
            CompareTerms(expected.Terms, actual.Terms);
        }

        static void CompareTerms(Term[] expected, IReadOnlyList<DeterminantTerm> actual)
        {
            Assert.Equal(expected.Length, actual.Count);
            foreach (var (a, b) in expected.Zip(actual))
            {
                Assert.Equal(a.Order, b.Order);
                Compare(a.Coefficient, b.Coefficient);
                Assert.Equal(a.Coordinates.Select(c => new DeterminantCoordinate(c.Degree, c.SourceCoordinate,
                    c.FrobeniusPower, c.Power, Rational.Parse(c.Shift))), b.Coordinates);
                Assert.Equal(a.Arguments.Length, b.Arguments.Count);
                for (var j = 0; j < a.Arguments.Length; j++) Assert.Equal(a.Arguments[j], b.Arguments[j]);
            }
        }

        // Open the same saved IDs in a fresh selector. Every Gauss
        // alternative uses the same window, including empty sums.
        var replay = Open(e.Group);
        for (var offset = 0; offset <= e.Cases[0].Terms.Length; offset += 2)
        {
            var page = replay.ExpressionPage(e.CharacterId, e.ClassId, offset, 2,
                e.OriginPower, e.AdditiveCharacterSquareClass);
            Assert.Equal((e.CharacterId, e.ClassId), (page.Character.Id, page.Class.Id));
            Assert.Equal(expression.Branch.Id, page.Branch.Id);
            Assert.Equal(expression.Degree, page.Degree);
            Assert.Equal(e.Origin, page.OriginPower);
            Assert.Equal(e.AdditiveCharacterSquareClass, page.AdditiveCharacterSquareClass);
            Assert.Equal(factor.ScalarDiscrepancy, page.CentralFactor.ScalarDiscrepancy);
            Assert.Equal(factor.ScalarCoefficients, page.CentralFactor.ScalarCoefficients);
            Assert.Equal(expression.Cases.Count, page.Cases.Count);
            foreach (var (expected, actual) in e.Cases.Zip(page.Cases))
            {
                Assert.Equal(expected.Condition?.Residue, actual.FieldResidue);
                Assert.Equal(expected.Condition?.Alternatives ?? [], actual.Alternatives);
                var end = offset + 2;
                Assert.Equal<int?>(expected.Terms.Length > end ? end : null, actual.Terms.NextOffset);
                CompareTerms(expected.Terms.Skip(offset).Take(2).ToArray(), actual.Terms.Items);
            }
        }

        foreach (var p in e.Values)
        {
            var field = picker.At(p.FieldSize);
            var row = field.Character(e.CharacterId, Integers(p.Character),
                p.Central?.Weight is { } w ? Integers(w) : null, p.Central?.Extension);
            var column = field.Class(e.ClassId, Integers(p.ClassCoordinates), p.Central?.Torus?.Select(Rational.Parse).ToArray());
            Assert.Single(expression.Cases, c => c.Admits(p.FieldSize));
            Compare(p.Polynomial, expression.PolynomialValue(row, column));
            var v = expression.Specialize(row, column);
            var central = new DeterminantCentralCoordinates(
                p.Central?.Weight is { } weights ? Integers(weights) : null, p.Central?.Extension,
                p.Central?.Torus?.Select(Rational.Parse).ToArray());
            Assert.Equal(v, replay.Specialize(e.CharacterId, e.ClassId, p.FieldSize, Integers(p.Character),
                Integers(p.ClassCoordinates), central, e.OriginPower, e.AdditiveCharacterSquareClass));
            Assert.Equal(row.Degree, v.Degree);
            Assert.Equal(p.Value.A.Number(), v.Constant);
            Assert.Equal(p.Value.B.Number(), v.RadicalCoefficient);
            Assert.Equal(BigInteger.Parse(p.Value.Radicand), v.Radicand);
        }

        static BigInteger[] Integers(int[] a) => a.Select(i => new BigInteger(i)).ToArray();
    }

    [Theory]
    [InlineData(TypeAGroup.PGL)]
    [InlineData(TypeAGroup.PGU)]
    public void TheTwoAdjointPlanesAtThreeRecoverTheS4Table(TypeAGroup group)
    {
        var picker = OrdinaryCharacterSelector.TypeA(OrdinaryCharacterSelector.TypeABranches(group, 2)
            .Single(b => b.Admits(3)));
        var field = picker.At(3);
        var classes = field.Classes().OrderBy(c => c.ClassSize).ThenBy(c => c.Family.Obstruction).ToArray();
        Assert.Equal<BigInteger>([1, 3, 6, 6, 8], classes.Select(c => c.ClassSize));
        var table = field.Characters().Select(r => classes.Select(c =>
        {
            var value = picker.Expression(r.Family.Id, c.Family.Id).Specialize(r, c);
            Assert.Equal(BigInteger.One, value.Radicand);
            return value.Constant.RationalValue;
        }).ToArray()).ToArray();
        // The two classes of size six can be interchanged. Character rows distinguish them together.
        string[] expected = ["1 1 1 1 1", "1 1 -1 -1 1", "2 2 0 0 -1", "3 -1 1 -1 0", "3 -1 -1 1 0"];
        Assert.Equal(expected.Order(), table.Select(r => string.Join(" ", r)).Order());
    }

    [Fact]
    public void UnitaryPlaneTraceDifferencesAgreeWithTheIndependentHermitianCalculation()
    {
        var picker = OrdinaryCharacterSelector.TypeA(OrdinaryCharacterSelector.TypeABranches(TypeAForm.Unitary, 4, 2)
            .Single(b => b.Admits(3)));
        var field = picker.At(3);
        var rows = new[] { 0, 1 }.Select(i => field.ReduceCharacter([new(2, 1, 2)], index: i)).ToArray();
        DeterminantPrimary[][] lifts = [[new(1, 0, 4)], [new(1, 0, 2, 2)], [new(1, 0, 2), new(1, 2, 2)]];
        Assert.Equal<Cyclotomic>([-3, -9, -3], lifts.Select(lift =>
        {
            var c = field.ReduceClass(lift, 0);
            Cyclotomic Entry(DeterminantCharacter r) =>
                picker.Expression(r.Family.Id, c.Family.Id).Specialize(r, c).Constant;
            return Entry(rows[0]) - Entry(rows[1]);
        }));
    }

    [Fact]
    public void TheCentralPhaseIncludesBothTheTorusAndTheCorrectingScalar()
    {
        // In (Gₘ × SL₂)/μ₂ the two torus points differ by −1. The
        // cuspidal row with exponent one takes opposite values there.
        var branch = OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 2, 2, [1], [[1]])
            .Single(b => b.Admits(3));
        var picker = OrdinaryCharacterSelector.TypeA(branch);
        var field = picker.At(3);
        DeterminantClass Column(int j) =>
            field.ReduceClass([new(2, 1, 1)], new Rational(1, 4), [new Rational(j, 4)]);
        var a = Column(3);
        var b = Column(1);
        Assert.Equal(1, a.Family.Obstruction);
        var r = field.ReduceCharacter([new(2, 1, 1)], [1], scalarWeight: 1);
        var expression = picker.Expression(r.Family.Id, a.Family.Id);
        Assert.Equal(Rational.Zero, expression.CentralPhase(r, a));
        Assert.Equal(new Rational(1, 2), expression.CentralPhase(r, b));
        var z = Cyclotomic.RootOfUnity(8);
        Assert.Equal(-(z + z.Pow(3)), expression.Specialize(r, a).Constant);
        Assert.Equal(z + z.Pow(3), expression.Specialize(r, b).Constant);
    }

    [Fact]
    public void RequiresExactFamilyAndFieldAgreementAndPreservesExpansionLimits()
    {
        var e = Samples[0];
        var picker = Open(e.Group);
        var expression = picker.Expression(e.CharacterId, e.ClassId);
        var field = picker.At(3);
        var row = field.Character(e.CharacterId, [0]);
        var column = field.Class(e.ClassId, [0]);
        var other = field.Characters().First(r => r.Family.Id != e.CharacterId);
        Assert.Throws<ArgumentException>(() => expression.Specialize(other, column));
        Assert.Throws<ArgumentException>(() => expression.Specialize(row, picker.At(27).Class(e.ClassId, [0])));
        Assert.Throws<ArgumentException>(() => expression.Specialize(row, field.Classes().First(c => c.Family.Id != e.ClassId)));
        Assert.Throws<ArgumentException>(() => picker.Expression(e.ClassId, e.CharacterId));
        Assert.Throws<InvalidOperationException>(() => picker.Expression(e.CharacterId, e.ClassId, maximumTerms: 1));
        var even = Samples.First(x => x.Group.FieldIndex == 3);
        Assert.Throws<ArgumentException>(() => Open(even.Group).Expression(even.CharacterId, even.ClassId,
            additiveCharacterSquareClass: -1));
    }

    [Fact]
    public void LargeFieldsDoNotRequireAnAmbientCyclotomicConductor()
    {
        var q = (BigInteger.One << 61) - 1;
        var e = Samples[0];
        var picker = Open(e.Group);
        var field = picker.At(q);
        var row = field.Character(e.CharacterId, [(q - 3) / 2]);
        var c = field.Class(e.ClassId, [0]);
        var value = picker.Expression(e.CharacterId, e.ClassId).Specialize(row, c);
        Assert.Equal(q, value.Radicand);
        Assert.Equal(Cyclotomic.RootOfUnity(4) * new Rational(1, 2), value.RadicalCoefficient);
    }
}
