using System.Numerics;

namespace Chevie.Tests;

public class SpinVectorValueIndependentTests
{
    [Theory]
    [InlineData(SpinImage.Spin, 9)]
    [InlineData(SpinImage.Omega, 5)]
    [InlineData(SpinImage.ProjectiveOmega, 5)]
    public void A5PermutationCharactersOnEveryLift(SpinImage image, int count)
    {
        // Spin₃(5) = 2.A₅. Subtract the constants in the actions on
        // five letters and on the six Sylow 5-subgroups (the projective line).
        var s = OrdinaryCharacterSelector.Spin(3, 5, image: image);
        var rows = s.Families.Where(r => r.Sources[0].Kind == SpinCharacterKind.Vector && r.Count(5) > 0)
            .ToDictionary(r => (int)r.Degree.Evaluate(5).Numerator);
        Assert.Equal([1, 4, 5], rows.Keys.Order());
        // The quadratic pool in the quotient changes the canonical
        // U₁ start from 1 to 2, even though the A₅ character is the same.
        var start = image == SpinImage.ProjectiveOmega ? 2 : 1;
        Assert.Throws<ArgumentException>(() => rows[4].Representative(5, [3 - start]));
        var classes = s.Classes.Classes(5).ToArray();
        Assert.Equal(count, classes.Length);
        foreach (var c in classes)
        {
            var vector = c.Family.Projection;
            var fixedPoints = vector switch
            {
                { Negative: not null } => (Letters: 1, Lines: 2),       // double transposition
                { Positive.Partition: [3] } => (Letters: 0, Lines: 1), // five-cycle
                { Positive.Partition: [1] } => (Letters: 2, Lines: 0), // three-cycle
                _ => (Letters: 5, Lines: 6)
            };
            Check(1, [], 1);
            Check(4, [start], fixedPoints.Letters - 1);
            Check(5, [], fixedPoints.Lines - 1);

            void Check(int degree, BigInteger[] k, int expected)
            {
                var result = s.Specialize(rows[degree].Id, c.Family.Id, 5, k, c.Vector.Starts!.Residues);
                Assert.Equal((Cyclotomic)expected, result.Value);
                Assert.Equal(c.Lift, result.Point.Class.Lift);
                Assert.Equal(c.Spinor, result.Point.Class.Spinor);
            }
        }
    }

    [Fact]
    public void TwoRulingsOfTheSplitQuadricSelectOppositeSteinbergFactors()
    {
        // Spin₄⁺(3) = SL₂(3) × SL₂(3). A very-even element acts as a
        // transvection on one ruling (one fixed point) and fixes all four on the other.
        var s = OrdinaryCharacterSelector.Spin(4, 3);
        var rows = s.Families.Where(r => r.Sources[0] is { Kind: SpinCharacterKind.Vector,
            First.Rank: 2, First.CharacterIndex: 1 }).ToArray();
        var columns = s.Classes.Families.Where(c => c.Projection.Positive?.Partition is [2, 2]).ToArray();
        Assert.Equal([1, -1], rows.Select(r => r.Sources[0].Orientation!.Value));
        Assert.Equal([SOOrientation.Even, SOOrientation.Odd], columns.Select(c => c.Projection.Orientation).Distinct());
        foreach (var r in rows)
        foreach (var c in columns)
        {
            var same = (r.Sources[0].Orientation == 1) == (c.Projection.Orientation == SOOrientation.Even);
            var result = s.Specialize(r.Id, c.Id, 3);
            Assert.Equal(new BigInteger(3), result.Degree);
            Assert.Equal((Cyclotomic)(same ? 3 : 0), result.Value);
        }
    }

    [Fact]
    public void NonsplitFourSpaceAgreesWithTheActionsOfA6()
    {
        // Ω₄⁻(3) = PSL₂(9) = A₆. The two degree-five permutation
        // constituents exchange the single and double three-cycles.
        var s = OrdinaryCharacterSelector.Spin(4, 3, -1, SpinImage.Omega);
        var rows = s.Families.Where(r => r.Sources[0].Kind == SpinCharacterKind.Vector && r.Count(3) > 0).ToArray();
        var steinberg = rows.Single(r => r.Degree.Evaluate(3) == 9);
        var pair = rows.Where(r => r.Mark.Constituent.HasValue).ToArray();
        Assert.Equal([1, -1], pair.Select(r => r.Mark.Constituent!.Value));
        var classes = s.Classes.Classes(3).ToArray();
        Assert.Equal(7, classes.Length);
        foreach (var c in classes)
        {
            // Count fixed lines of the rank-one action on P¹(F₉), then
            // subtract the trivial character. Order-five elements are elliptic.
            var p = c.Family.Projection;
            var lines = p.Positive?.Partition switch
            {
                [1, 1, 1, 1] => 10,
                [3, 1] => 1,
                _ when p.Negative != null => 2,
                _ => 0
            };
            Assert.Equal((Cyclotomic)(lines - 1), Value(steinberg));
            if (p.Positive?.Partition is [3, 1])
            {
                var sign = p.Positive.Signs[0];
                Assert.Equal((Cyclotomic)(sign == 1 ? -1 : 2), Value(pair[0]));
                Assert.Equal((Cyclotomic)(sign == 1 ? 2 : -1), Value(pair[1]));
            }

            Cyclotomic Value(SpinCharacterFamily r) =>
                s.Specialize(r.Id, c.Family.Id, 3, [], c.Vector.Starts!.Residues).Value;
        }
    }

    [Fact]
    public void EllipticRankOneSumIsIndependentOfTheCoveringLift()
    {
        var s = OrdinaryCharacterSelector.Spin(3, 1);
        var row = s.Families.Single(r => r.Sources[0].Kind == SpinCharacterKind.Vector &&
            r.Orbits.Coordinates is [{ Pool.Sign: -1, First: [1] }]);
        var columns = s.Classes.Families.Where(c => c.Reference.Orbits.Coordinates is
            [{ Pool.Sign: -1, First: [1] }] && c.Count(9) > 0).ToArray();
        Assert.Equal([1, -1], columns.Select(c => c.Marks.Lift));
        // The canonical square in the cyclic torus of order ten has
        // order five. The cuspidal value is the negative Weyl orbit sum.
        var z = Cyclotomic.RootOfUnity(5);
        foreach (var c in columns)
        {
            var value = s.Specialize(row.Id, c.Id, 9, [1], [2]);
            Assert.Equal(-(z + z.Pow(4)), value.Value);
            Assert.Equal(new BigInteger(8), value.Degree);
        }
    }

    [Fact]
    public void ArbitraryPrecisionPrimePowerDoesNotRequireALargeConductor()
    {
        var q = BigInteger.Pow(3, 42);
        var s = OrdinaryCharacterSelector.Spin(3, 1);
        var row = s.Families.Single(r => r.Sources[0] is { Kind: SpinCharacterKind.Vector, First.CharacterIndex: 0 });
        var id = s.Classes.Families.First(c => c.Projection.Positive?.Partition is [1, 1, 1]);
        var value = s.Specialize(row.Id, id.Id, q);
        Assert.Equal(q, value.Degree);
        Assert.Equal(new Rational(q), value.Value.RationalValue);
    }
}
