using System.Numerics;

namespace Chevie.Tests;

public class OOddIndependentTests
{
    [Fact]
    public void TheTwoSignsGiveTheDirectProductOfS4WithTheScalarGroup()
    {
        var full = OrdinaryCharacterSelector.OOdd(1, 3);
        var image = OrdinaryCharacterSelector.POImageOdd(1, 3);
        var proper = OrdinaryCharacterSelector.PSOImageOdd(1, 3);
        Assert.Equal(48, full.GroupOrder.Evaluate(3).Numerator);
        Assert.Equal(10, full.ClassCount(3));
        Assert.Equal(10, full.CharacterCount(3));
        Assert.Equal(2 * image.GroupOrder, full.GroupOrder);
        Assert.Equal(image.GroupOrder, proper.GroupOrder);
        Assert.Equal(5, image.ClassCount(3));
        Assert.Equal(5, proper.CharacterCount(3));

        // SO(3,3) acts as S4 on four singular lines. Its degree-two row
        // comes from the action on the three partitions into two pairs.
        // Ordered marks below refer to h in g = c h, including when c = −1.
        (string Label, int Size, int Lines, int Pairings, int Sign)[] classes =
        [
            ("+ 1 −1[1]", 6, 0, 1, -1),          // 4-cycle
            ("+ 1 − split 11", 6, 2, 1, -1),     // transposition
            ("+ 1 − nonsplit 11", 3, 0, 3, 1),   // two transpositions
            ("+ 11", 1, 4, 3, 1),                // identity
            ("+ 2", 8, 1, 0, 1)                  // 3-cycle
        ];
        var rows = full.Characters().Items.Where(r => full.Multiplicity(r.Id, 3) > 0).ToArray();
        var columns = full.Classes().Items.Where(c => full.Multiplicity(c.Id, 3) > 0).ToArray();
        Assert.Equal(10, rows.Length);
        Assert.Equal(10, columns.Length);
        foreach (var c in columns)
        {
            var x = classes.Single(t => t.Label == c.Orthogonal.Label);
            Assert.Equal(x.Size, c.ClassSize.Evaluate(3).Numerator);
            var turns = new Dictionary<string, Rational>();
            if (c.Orbits.Count != 0) turns.Add("x1", new(1, 4));
            foreach (var row in rows)
            {
                var trace = row.Orthogonal.Label switch
                {
                    "(0 | ) −1[1]" => x.Pairings - 1,
                    "(0,1 | 1)" => x.Lines - 1,
                    "(1 | )" => 1,
                    "(0 | ) −1 (0,1 | 1)" => x.Sign * (x.Lines - 1),
                    "(0 | ) −1 (1 | )" => x.Sign,
                    _ => throw new InvalidDataException(row.Label)
                };
                BigInteger[] k = row.Orbits.Count == 0 ? [] : [1];
                var point = full.Representative(row.Id, c.Id, 3, turns, k);
                var expected = c.ScalarSign == -1 && row.CentralSign == -1 ? -trace : trace;
                Assert.Equal<Cyclotomic>(expected, full.Specialize(point).Value);
                foreach (var target in new[] { image, proper })
                {
                    if (row.CentralSign == 1)
                        Assert.Equal<Cyclotomic>(trace, target.SpecializeLift(point).Value);
                    else
                        Assert.Throws<ArgumentException>(() => target.SpecializeLift(point));
                }
            }
        }
    }

    [Fact]
    public void AScalarSignIsAFixedPowerAndNeverAnExtraFreeCoordinate()
    {
        var s = OrdinaryCharacterSelector.OOdd(1);
        var row = s.Characters(offset: 1, limit: 1).Items.Single();
        var pair = s.Classes(limit: 2);
        Assert.Equal(2, pair.NextOffset);
        Assert.Equal(-1, row.CentralSign);
        Assert.Single(row.Inputs);
        var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 8) };
        var z = Cyclotomic.RootOfUnity(8);
        foreach (var c in pair.Items)
        {
            Assert.Single(c.Inputs);
            var e = s.Expression(row.Id, c.Id);
            Assert.Equal(2, e.Terms.Count);
            foreach (var term in e.Terms)
            {
                Assert.Equal(LaurentPolynomial.One, term.Coefficient);
                var power = Assert.Single(term.Powers);
                Assert.Equal(c.ScalarSign, Assert.IsType<CharacterArgument.Constant>(power.Argument).Value);
                Assert.Equal(LaurentPolynomial.One, power.Exponent);
            }
            var result = s.Specialize(row.Id, c.Id, 9, roots, [1]);
            Assert.Equal(c.ScalarSign!.Value * (z + z.Conjugate()), result.Value);
            Assert.Equal(10, result.Degree);
            Assert.Throws<ArgumentException>(() => e.Specialize(9, roots, [1, 0]));
            Assert.Throws<ArgumentException>(() => e.Specialize(9, roots, [4]));
            Assert.Throws<ArgumentException>(() => e.Specialize(9, new Dictionary<string, Rational>(roots) { ["c"] = 0 }, [1]));
            Assert.Throws<ArgumentOutOfRangeException>(() => e.Specialize(3, roots, [1]));
        }
    }

    [Fact]
    public void AProjectedMixedRowKeepsBothOrderedSOPhasesAcrossLifts()
    {
        var full = OrdinaryCharacterSelector.OOdd(3);
        var rows = full.Characters(limit: 200).Items.Where(r => r.Orthogonal.Label == "(0,1,2 | ) +1[1]").ToArray();
        var columns = full.Classes(limit: 150).Items.Where(c => c.Orthogonal.Label == "+ 1 − split 2,2(11) +1[1]").ToArray();
        Assert.Equal(2, rows.Length);
        Assert.Equal(2, columns.Length);
        var z = Cyclotomic.RootOfUnity(8);
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 8) };
        var images = new[] { OrdinaryCharacterSelector.POImageOdd(3), OrdinaryCharacterSelector.PSOImageOdd(3) };
        foreach (var column in columns)
        {
            var lift = full.Representative(rows[0].Id, column.Id, 9, turns, [-7]);
            foreach (var image in images)
            {
                var result = image.SpecializeLift(lift);
                Assert.Equal(4 * (z + z.Conjugate()), result.Value);
                Assert.Equal(new[] { new SpCharacterContribution(4, z), new SpCharacterContribution(4, z.Conjugate()) }, result.Terms);
                // The same two phases cancel over F5. Descent still requires central sign +1.
                var negative = full.Representative(rows[1].Id, column.Id, 5, new Dictionary<string, Rational> { ["x1"] = new(1, 4) }, [1]);
                Assert.Equal(Cyclotomic.Zero, full.Specialize(negative).Value);
                Assert.Throws<ArgumentException>(() => image.SpecializeLift(negative));
            }
            Assert.Throws<ArgumentException>(() => full.SpecializeLift(lift));
            Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.POImageOdd(1).SpecializeLift(lift));
            Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.POImageOdd(3, 3).SpecializeLift(lift));
        }
    }

    [Fact]
    public void StableIdsDistinguishTheTwoImagesAndGuardIncompatibleLifts()
    {
        var full = OrdinaryCharacterSelector.OOdd(1);
        var image = OrdinaryCharacterSelector.POImageOdd(1);
        var proper = OrdinaryCharacterSelector.PSOImageOdd(1);
        var row = image.Characters(limit: 1).Items.Single();
        var c = image.Classes(limit: 1).Items.Single();
        Assert.Null(row.CentralSign);
        Assert.Null(c.ScalarSign);
        Assert.Throws<ArgumentException>(() => proper.Character(row.Id));
        Assert.Throws<ArgumentException>(() => full.Class(c.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.POImageOdd(1, 3).Class(c.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.POImageOdd(2).Character(row.Id));
        var q = BigInteger.Pow(3, 100);
        var point = image.Representative(row.Id, c.Id, q, new Dictionary<string, Rational> { ["x1"] = new(1, 5) }, [2 - q]);
        var z = Cyclotomic.RootOfUnity(5);
        Assert.Equal(z + z.Conjugate(), image.Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => proper.Specialize(point));
        Assert.Throws<ArgumentException>(() => image.SpecializeLift(point));
        Assert.Throws<ArgumentOutOfRangeException>(() => image.ExpressionPage(row.Id, c.Id, limit: 0));
        Assert.Throws<InvalidOperationException>(() => image.ExpressionPage(row.Id, c.Id, limit: 1, maximumTerms: 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.OOdd(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.PSOImageOdd(1, 2));
    }
}
