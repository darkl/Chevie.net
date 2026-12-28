using System.Numerics;
using static Chevie.Tests.ProjectiveSymplecticCharacteristicTwoTests;

namespace Chevie.Tests;

public class ProjectiveSymplecticCharacteristicTwoIndependentTests
{
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void Sp4AtEightLineGeometryIdentifiesBothOrderedConstituents(bool adjoint)
    {
        // Long-root-parabolic invariants in W(C2) select bipartitions (1|1) and (11|).
        // Their defect-one symbols are (0,2|1) and (1,2|0), respectively.
        var s = Open(adjoint, 2);
        var rows = new[] { Row([0, 2], [1]), Row([1, 2], [0]) };
        Assert.Equal(new BigInteger[] { 324, 260 }, rows.Select(r => r.Degree.Evaluate(8).Numerator));
        var columns = s.Classes(limit: 1000).Items;
        var transvection = columns.Single(c => c.Class.SelfDual?.UnipotentLabel == "211");
        var split = columns.Single(c => c.Class.SelfDual == null && c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] &&
            c.Orbits.All(o => o.Partition.SequenceEqual(new[] { 1 })));
        Assert.Equal(new[] { 324, 260 }, Constituents(LineTraces(v => v)));
        var t = LineTraces(v => [v[0] ^ v[2], v[1], v[2], v[3]]);
        var h = LineTraces(v => [Mul(2, v[0]), Mul(4, v[1]), Mul(5, v[2]), Mul(7, v[3])]);
        Assert.Equal((73, 0), t); Assert.Equal((4, 77), h);
        Assert.Equal(new[] { 36, 36 }, Constituents(t)); Assert.Equal(new[] { 2, 1 }, Constituents(h));
        var fixedMarks = adjoint ? new Dictionary<string, Rational> { ["mu"] = Rational.Zero } : new();
        var splitMarks = new Dictionary<string, Rational>(fixedMarks) { ["x1"] = new(1, 7), ["x2"] = new(2, 7) };
        for (var i = 0; i < rows.Length; i++)
        {
            Assert.Equal((Cyclotomic)Constituents(t)[i], s.Specialize(rows[i].Id, transvection.Id, 8, fixedMarks, []).Value);
            Assert.Equal((Cyclotomic)Constituents(h)[i], s.Specialize(rows[i].Id, split.Id, 8, splitMarks, []).Value);
            if (adjoint)
            {
                var lift = new Dictionary<string, Rational> { ["mu"] = new(6, 7), ["x1"] = new(4, 7), ["x2"] = new(5, 7) };
                Assert.Equal((Cyclotomic)Constituents(h)[i], s.Specialize(rows[i].Id, split.Id, 8, lift, []).Value);
                Assert.Equal((Cyclotomic)36, s.Specialize(rows[i].Id, transvection.Id, 8,
                    new Dictionary<string, Rational> { ["mu"] = new(6, 7) }, []).Value);
                Assert.Throws<ArgumentException>(() => s.Specialize(rows[i].Id, transvection.Id, 8, fixedMarks, [4]));
            }
        }
        Assert.Equal(new Rational(4095), transvection.ClassSize.Evaluate(8));
        Assert.Equal(new Rational(49), split.CentralizerOrder.Evaluate(8));

        ProjectiveSymplecticCharacteristicTwoCharacterFamily Row(int[] upper, int[] lower) =>
            s.Characters(limit: 1000).Items.Single(r => r.Orbits.Count == 0 && r.PositiveSymbol.Upper.SequenceEqual(upper) &&
                r.PositiveSymbol.Lower.SequenceEqual(lower));
    }

    [Fact]
    public void GSpScalarCharacterUsesTheMultiplierExponentFourRatherThanOne()
    {
        var s = OrdinaryCharacterSelector.GSpCharacteristicTwo(2);
        var rows = new[] { Row([0, 2], [1]), Row([1, 2], [0]) };
        var columns = s.Classes(limit: 1000).Items;
        var transvection = columns.Single(c => c.Class.SelfDual?.UnipotentLabel == "211");
        var scalar = columns.Single(c => c.Class.SelfDual?.UnipotentLabel == "1111");
        var z = Cyclotomic.RootOfUnity(7);
        foreach (var row in rows)
        {
            var value = s.Specialize(row.Id, transvection.Id, 8, new Dictionary<string, Rational> { ["mu"] = new(6, 7) }, [4]);
            Assert.Equal(36 * z.Pow(3), value.Value);
            Assert.NotEqual(36 * z.Pow(6), value.Value);
            // (alpha^3 t)^2=alpha^6 I; the new multiplier is alpha^5.
            Assert.Equal(row.Degree.Evaluate(8) * z.Pow(6), s.Specialize(row.Id, scalar.Id, 8,
                new Dictionary<string, Rational> { ["mu"] = new(5, 7) }, [4]).Value);
        }
        GSpCharacteristicTwoCharacterFamily Row(int[] upper, int[] lower) =>
            s.Characters(limit: 1000).Items.Single(r => r.Orbits.Count == 0 && r.PositiveSymbol.Upper.SequenceEqual(upper) &&
                r.PositiveSymbol.Lower.SequenceEqual(lower));
    }

    [Theory]
    [InlineData(false, 2)]
    [InlineData(true, 2)]
    [InlineData(false, 4)]
    [InlineData(true, 4)]
    [InlineData(false, 8)]
    [InlineData(true, 8)]
    public void OrdersClassMassAndDegreeSquaresAgreeWithTheTrivialRationalScalarKernel(bool adjoint, int q)
    {
        var s = Open(adjoint, 2); var sp = OrdinaryCharacterSelector.SpCharacteristicTwo(2);
        Assert.Equal(sp.GroupOrder, s.GroupOrder); Assert.Equal(sp.ClassCount(q), s.ClassCount(q));
        Assert.Equal(s.ClassCount(q), s.CharacterCount(q));
        Assert.Equal(s.GroupOrder.Evaluate(q), s.Characters(limit: 1000).Items.Aggregate(Rational.Zero,
            (sum, r) => sum + new Rational(s.Multiplicity(r.Id, q)) * r.Degree.Evaluate(q).Pow(2)));
        Assert.Equal(s.GroupOrder.Evaluate(q), s.Classes(limit: 1000).Items.Aggregate(Rational.Zero,
            (sum, c) => sum + new Rational(s.Multiplicity(c.Id, q)) * c.ClassSize.Evaluate(q)));
    }

    [Fact]
    public void ReplayAndZeroExpressionsKeepTheirQuotientAndOriginalChart()
    {
        var s = Open(true, 1);
        var row = s.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Sign: -1 }]);
        var col = s.Classes(limit: 100).Items.Single(c => c.Orbits is [{ Sign: 1 }]);
        var full = s.Expression(row.Id, col.Id); Assert.Empty(full.Terms);
        var values = new Dictionary<string, Rational> { ["mu"] = new(1, 3), ["x1"] = new(1, 3) };
        var digits = new BigInteger[] { 1 };
        var point = s.Representative(row.Id, col.Id, 4, values, digits);
        values["mu"] = new(1, 5); digits[0] = 0;
        Assert.Equal(new Rational(1, 3), point.Eigenvalues["mu"]); Assert.Equal(BigInteger.One, point.Exponents[0]);
        Assert.Equal(Cyclotomic.Zero, Open(true, 1).Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => Open(false, 1).Specialize(point));
        Assert.Throws<ArgumentException>(() => Open(true, 2).Specialize(point));
        Assert.Throws<ArgumentException>(() => full.Specialize(4, values, [1]));
        Assert.Throws<ArgumentException>(() => full.Specialize(4, point.Eigenvalues, [0]));
        Assert.Throws<ArgumentException>(() => full.Specialize(4, point.Eigenvalues, [1, 0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => full.Specialize(3, point.Eigenvalues, [1]));
        Assert.Throws<ArgumentException>(() => s.Class(Open(false, 1).Classes(limit: 1).Items[0].Id));
        Assert.Throws<ArgumentException>(() => s.Expression(row.Id, Open(false, 1).ClassCatalog.ClassInfo([new(1, 1, 1)])));
        Assert.Throws<ArgumentOutOfRangeException>(() => s.Expression(row.Id, col.Id, 0));
        Assert.Equal(Open(false, 2).ClassCount(BigInteger.Pow(2, 100)), Open(true, 2).CharacterCount(BigInteger.Pow(2, 100)));
    }

    private static int[] Constituents((int Fixed, int Adjacent) trace)
    {
        // The symplectic line graph has eigenvalues 72, 7 and -9 on 1, rho and sigma.
        var first = (trace.Adjacent + 9 * trace.Fixed - 81) / 16;
        return [first, trace.Fixed - 1 - first];
    }

    private static (int Fixed, int Adjacent) LineTraces(Func<int[], int[]> image)
    {
        var fixedCount = 0; var adjacent = 0; var total = 0;
        for (var pivot = 0; pivot < 4; pivot++)
            for (var tail = 0; tail < (1 << (3 * (3 - pivot))); tail++)
            {
                var v = new int[4]; v[pivot] = 1;
                for (var j = pivot + 1; j < 4; j++) v[j] = (tail >> (3 * (j - pivot - 1))) & 7;
                total++; var w = image(v); var first = Array.FindIndex(w, x => x != 0);
                var inverse = 1; for (var j = 0; j < 6; j++) inverse = Mul(inverse, w[first]);
                var same = Enumerable.Range(0, 4).All(j => Mul(w[j], inverse) == v[j]);
                if (same) fixedCount++;
                else if ((Mul(v[0], w[2]) ^ Mul(v[2], w[0]) ^ Mul(v[1], w[3]) ^ Mul(v[3], w[1])) == 0) adjacent++;
            }
        Assert.Equal(585, total);
        return (fixedCount, adjacent);
    }
    // F8=F2[alpha]/(alpha^3+alpha+1), using supplied alpha, without root search or logarithms.
    private static int Mul(int x, int y)
    {
        var result = 0;
        for (; y != 0; y >>= 1)
        {
            if ((y & 1) != 0) result ^= x;
            x <<= 1; if ((x & 8) != 0) x ^= 11;
        }
        return result;
    }
}
