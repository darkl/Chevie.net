using System.Numerics;

namespace Chevie.Tests;

// Q(X) = det X on M₂(F₃). Left and right projective transformations act
// by X ↦ a X bᵀ. Transposition exchanges the two rulings. See PROVENANCE.md.
public class ProjectiveFourSpaceTests
{
    // Class order 1, (12), (12)(34), (123), (1234) in S₄ = PGL₂(3).
    private const int Id = 0, Transposition = 1, Double = 2, Three = 3, Four = 4;
    private static readonly int[] Centralizers = [24, 4, 8, 3, 4];
    private static readonly int[][] S4 =
    [
        [1, 1, 1, 1, 1], [1, -1, 1, 1, -1], [2, 0, 2, -1, 0],
        [3, 1, -1, 0, -1], [3, -1, -1, 0, 1]
    ];

    // For an outer column A is the product class. Eigenvalue starts are
    // eighths of a turn. A square-chart start belongs to the isometry g/c.
    private sealed record Column(int A, int B, string Label, params int[] Starts)
    {
        internal bool Outer => B < 0;
        internal bool Nonsquare => S4[1][A] * (Outer ? 1 : S4[1][B]) < 0;
        internal Dictionary<string, Rational> Turns(bool negate)
        {
            var c = new Rational(Nonsquare ? 1 : 0, 4) + new Rational(negate ? 1 : 0, 2);
            var values = new Dictionary<string, Rational> { ["mu"] = 2 * c, ["c"] = c };
            for (var i = 0; i < Starts.Length; i++)
                values["x" + (i + 1)] = new Rational(Starts[i] + (negate && Nonsquare ? 4 : 0), 8);
            return values;
        }
    }

    // Match the actual rooted partitions, signed spectra and ruling, never
    // a stream index. In the even frame the left involution has the first
    // torus start, while the very-even label 11,2 acts on the right.
    private static readonly Column[] Inner =
    [
        new(Id, Id, "proper square + split 11,11 scalar 1"),
        new(Three, Three, "proper square + split 2,2(11) scalar 1"),
        new(Id, Three, "proper square + split 11,2 even scalar 1"),
        new(Double, Id, "proper square −1[1,1] even scalar 2", 2),
        new(Double, Three, "proper square −1[2] even scalar 2", 2),
        new(Transposition, Four, "proper square +2[1] even scalar 2", 1),
        new(Transposition, Transposition, "proper square + split 11 − split 11 scalar 2"),
        new(Four, Four, "proper square + nonsplit 11 −1[1] scalar 1", 2),
        new(Double, Double, "proper square + nonsplit 11 − nonsplit 11 scalar 2"),
        new(Transposition, Id, "proper nonsquare +1[1,1] even scalar 2", 0),
        new(Transposition, Three, "proper nonsquare +1[2] even scalar 2", 0),
        new(Four, Double, "proper nonsquare −1[1] −1[1] even scalar 2", 1, 5),
        new(Four, Id, "proper nonsquare −1[1,1] even scalar 1", 1),
        new(Four, Three, "proper nonsquare −1[2] even scalar 1", 1),
        new(Transposition, Double, "proper nonsquare return split 11 even scalar 2")
    ];

    private static readonly Column[] Outer =
    [
        new(Id, -1, "outer square + 1 -1 − 11 1 scalar 1"),
        new(Transposition, -1, "outer nonsquare return 1 +1[1] scalar 2", 0),
        new(Double, -1, "outer square + 1 1 − 1 1 −1[1] scalar 2", 2),
        new(Three, -1, "outer square + 1 -1 − 2 1 scalar 1"),
        new(Four, -1, "outer nonsquare return 1 −1[1] scalar 1", 1)
    ];

    // The signed primary and the two beta sets identify the factors before
    // computing any values. The odd frame swaps the factors first. The
    // spinor twist then acts on the left, the multiplier twist on both.
    private static (int Left, int Right) Factors(GSOCharacterFamily row)
    {
        const int trivial = 0, sign = 1, cusp = 2, standard = 3, twisted = 4;
        var s = row.Orthogonal;
        var (left, right) = (s.Orbits, s.Positive, s.Negative) switch
        {
            ([{ Sign: -1, Partition: [1, 1] }], null, null) => (cusp, standard),
            ([{ Sign: -1, Partition: [2] }], null, null) => (cusp, trivial),
            ([], { Rank: 1 }, { Rank: 1 }) => (cusp, cusp),
            _ => (s.Positive ?? s.Negative)?.Symbol switch
            {
                { Upper: [1, 2], Lower: [0, 1] } => (standard, standard),
                { Upper: [1], Lower: [1] } => (standard, trivial),
                { Upper: [2], Lower: [0] } => (trivial, trivial),
                _ => throw new InvalidOperationException(row.Label)
            }
        };
        if (s.Orientation == SOOrientation.Odd) (left, right) = (right, left);
        int[] twist = [sign, trivial, cusp, twisted, standard];
        if (s.SpinorTwist) left = twist[left];
        return row.Extension == GSOExtension.QuadraticTwist ? (twist[left], twist[right]) : (left, right);
    }

    private static BigInteger[] Starts(GSOCharacterFamily row) => row.Orbits.Count == 0 ? [] : [1];

    [Fact]
    public void ProperQuotientHasTheOrderedProductTable()
    {
        var catalog = OrdinaryCharacterSelector.PSOEven(2, qMod4: 3);
        var rows = catalog.Characters(limit: 100).Items.Where(r => catalog.Multiplicity(r.Id, 3) > 0).ToArray();
        Assert.Equal(25, rows.Length);
        Assert.Equal(25, rows.Select(r => Factors(r.Lift)).Distinct().Count());
        Assert.Equal(576, catalog.GroupOrder.Evaluate(3).Numerator);
        Assert.Equal(25, catalog.ClassCount(3));
        var columns = catalog.Classes(limit: 100).Items.ToDictionary(c => c.Label);
        var reversed = Inner.Where(c => c.A != c.B).Select(c =>
            new Column(c.B, c.A, c.Label.Replace(" even scalar", " odd scalar"), c.Starts));
        var ordered = Inner.Concat(reversed).ToArray();
        Assert.Equal(25, ordered.Select(c => (c.A, c.B)).Distinct().Count());
        Assert.Equal(25, ordered.Select(c => c.Label).Distinct().Count());
        foreach (var c in ordered)
        {
            var column = columns[c.Label];
            Assert.Equal(576 / (Centralizers[c.A] * Centralizers[c.B]), column.Class.ClassSize.Evaluate(3).Numerator);
            foreach (var row in rows)
            {
                var (i, j) = Factors(row.Lift);
                var value = S4[i][c.A] * S4[j][c.B];
                foreach (var negate in new[] { false, true })
                    Assert.Equal<Cyclotomic>(value, catalog.Specialize(row.Id, column.Id, 3,
                        c.Turns(negate), Starts(row.Lift)).Value);
            }
        }
    }

    [Fact]
    public void FullQuotientHasTheWreathProductTableOnBothScalarLifts()
    {
        var catalog = OrdinaryCharacterSelector.PGOEven(2, qMod4: 3);
        var rows = catalog.Characters(limit: 100).Items.Where(r => catalog.Multiplicity(r.Id, 3) > 0).ToArray();
        Assert.Equal(20, rows.Length);
        Assert.Equal(20, rows.Select(r =>
        {
            var (i, j) = Factors(r.Lift.Connected);
            return (Math.Min(i, j), Math.Max(i, j), r.Lift.Extension);
        }).Distinct().Count());
        Assert.Equal(1152, catalog.GroupOrder.Evaluate(3).Numerator);
        Assert.Equal(20, catalog.ClassCount(3));
        var columns = catalog.Classes(limit: 100).Items.ToDictionary(c => c.Label);
        Assert.Equal(20, Inner.Concat(Outer).Select(c => c.Label).Distinct().Count());
        foreach (var c in Inner.Concat(Outer))
        {
            var column = columns[c.Label];
            var centralizer = Centralizers[c.A] * (c.Outer ? 2 : Centralizers[c.B] * (c.A == c.B ? 2 : 1));
            Assert.Equal(1152 / centralizer, column.Class.ClassSize.Evaluate(3).Numerator);
            foreach (var row in rows)
            {
                var (i, j) = Factors(row.Lift.Connected);
                Assert.Equal(i != j, row.Lift.Extension == GOExtension.Induced);
                // The native positive extension of the cuspidal square is
                // minus the tensor swap. All other diagonal rows use the swap.
                var sign = (int)row.Lift.Extension * (i == 2 ? -1 : 1);
                var value = c.Outer ? sign * S4[i][c.A] : S4[i][c.A] * S4[j][c.B] +
                    (i == j ? 0 : S4[j][c.A] * S4[i][c.B]);
                foreach (var negate in new[] { false, true })
                    Assert.Equal<Cyclotomic>(value, catalog.Specialize(row.Id, column.Id, 3,
                        c.Turns(negate), Starts(row.Lift.Connected)).Value);
            }
        }
    }

    [Theory]
    [InlineData(Id, 1, 0, 0, 1, 2)]
    [InlineData(Transposition, 0, 1, 1, 0, 4)]
    [InlineData(Double, 0, 1, 2, 0, 4)]
    [InlineData(Three, 1, 1, 0, 1, 6)]
    [InlineData(Four, 0, 1, 1, 1, 8)]
    public void TransposeLiftsMatchOuterOrdersAndMultiplierMarks(int product, int a, int b, int c, int d, int order)
    {
        // X ↦ A Xᵀ on the four matrix units. Stop at a common scalar,
        // distinguishing the order-four classes by det A in F₃.
        var mark = Outer[product];
        Assert.Equal(mark.Nonsquare ? 2 : 1, (9 + a * d - b * c) % 3);
        int[] Step(int[] x) =>
        [
            (a * x[0] + b * x[1]) % 3, (a * x[2] + b * x[3]) % 3,
            (c * x[0] + d * x[1]) % 3, (c * x[2] + d * x[3]) % 3
        ];
        var basis = Enumerable.Range(0, 4).Select(i => Enumerable.Range(0, 4).Select(j => i == j ? 1 : 0).ToArray()).ToArray();
        var images = basis;
        for (var n = 1; n <= order; n++)
        {
            images = images.Select(Step).ToArray();
            var scalar = images[0][0];
            Assert.Equal(n == order, images.Zip(basis).All(p => p.First.SequenceEqual(p.Second.Select(x => scalar * x))));
        }
    }
}
