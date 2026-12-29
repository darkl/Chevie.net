namespace Chevie.Tests;

// In dimension three use PGL2 acting on trace-zero matrices. The spinor
// norm is det modulo squares, and the rational double cover is SL2 → PSL2.
public class SpinProjectionGeometryTests
{
    private readonly record struct Matrix(int A, int B, int C, int D);
    private readonly record struct Type(int Norm, int ProperOrder, int CoverOrder, int Stabilizer);

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(9)]
    public void ConjugationOnTraceZeroMatricesRecoversEachLiftStabilizer(int q)
    {
        var order = q * (q * q - 1);
        var actual = new Dictionary<Type, int>();
        foreach (var norm in new[] { 1, -1 })
        {
            var catalog = new SpinProjectionCatalog(3, q % 8, spinorNorm: norm);
            foreach (var family in catalog.Families)
            {
                var copies = (int)family.Orbits.Count(q);
                if (copies == 0) continue;
                var v = family.Projection;
                var proper = (int)v.CentralizerOrder.Evaluate(q).Numerator;
                var fiber = norm == 1 ? v.LiftFiber() : null;
                var cover = fiber == null ? 0 : (int)fiber.CentralizerOrder.Evaluate(q).Numerator;
                var mask = fiber?.Stabilizer.Sum(m => Bit(m.Spinor, m.Lift)) ?? 0;
                var key = new Type(norm, proper, cover, mask);
                actual[key] = actual.GetValueOrDefault(key) + copies * (order / proper);
            }
        }
        var expected = Matrices(q).GroupBy(x => x).ToDictionary(g => g.Key, g => g.Count());
        Assert.Equal(order, expected.Values.Sum());
        Assert.Equal(order / 2, expected.Where(e => e.Key.Norm == -1).Sum(e => e.Value));
        Assert.Equal(expected.Count, actual.Count);
        foreach (var (key, count) in expected) Assert.Equal(count, actual.GetValueOrDefault(key));
    }

    [Theory]
    [InlineData(4, 1, 3)]
    [InlineData(4, -1, 9)]
    [InlineData(5, 1, 5)]
    [InlineData(6, -1, 3)]
    [InlineData(6, 1, 7)]
    public void BothNormScopesHaveHalfTheMassAndTheLiftFibersHaveFullMass(int dimension, int witt, int q)
    {
        var lifted = Rational.Zero;
        foreach (var norm in new[] { 1, -1 })
        {
            var vector = Rational.Zero;
            foreach (var family in new SpinProjectionCatalog(dimension, q % 8, witt, norm).Families)
            {
                Rational count = family.Orbits.Count(q);
                if (count.IsZero) continue;
                var projection = family.Projection;
                vector += count / projection.CentralizerOrder.Evaluate(q);
                if (norm == -1) continue;
                var fiber = projection.LiftFiber();
                lifted += count * fiber.Representatives.Count / fiber.CentralizerOrder.Evaluate(q);
            }
            Assert.Equal(new Rational(1, 2), vector);
        }
        Assert.Equal(Rational.One, lifted);
    }

    private static int Bit(int spinor, int lift) => 1 << ((spinor == -1 ? 2 : 0) + (lift == -1 ? 1 : 0));

    private static IEnumerable<Type> Matrices(int q)
    {
        // F9 = F3[t]/(t²+1), with a + bt encoded by a + 3b.
        var p = q == 9 ? 3 : q;
        int Add(int x, int y) => (x % p + y % p) % p + p * ((x / p + y / p) % p);
        int Neg(int x) => (p - x % p) % p + p * ((p - x / p) % p);
        int Mul(int x, int y) => (x % p * (y % p) + p * p - x / p * (y / p)) % p
            + p * ((x / p * (y % p) + x % p * (y / p)) % p);
        int Dot(int a, int b, int c, int d) => Add(Mul(a, c), Mul(b, d));
        Matrix Product(Matrix x, Matrix y) => new(Dot(x.A, x.B, y.A, y.C), Dot(x.A, x.B, y.B, y.D),
            Dot(x.C, x.D, y.A, y.C), Dot(x.C, x.D, y.B, y.D));
        Matrix Negative(Matrix x) => new(Neg(x.A), Neg(x.B), Neg(x.C), Neg(x.D));

        var field = Enumerable.Range(0, q).ToArray();
        var squares = field.Select(x => Mul(x, x)).ToHashSet();
        var nonsquare = field.First(x => !squares.Contains(x));
        // The two determinant fibers represent PGL2 twice, via g and −g.
        var matrices = (from a in field from b in field from c in field from d in field
                        let det = Add(Mul(a, d), Neg(Mul(b, c)))
                        where det == 1 || det == nonsquare
                        select (X: new Matrix(a, b, c, d), Norm: det == 1 ? 1 : -1)).ToArray();
        var seen = new HashSet<Matrix>();
        foreach (var (x, norm) in matrices)
        {
            if (seen.Contains(x)) continue;
            seen.Add(Negative(x));
            var proper = 0;
            var cover = 0;
            var mask = 0;
            foreach (var (g, spinor) in matrices)
            {
                var gx = Product(g, x);
                var xg = Product(x, g);
                if (gx != xg && gx != Negative(xg)) continue;
                proper++;
                if (norm == -1) continue;
                mask |= Bit(spinor, gx == xg ? 1 : -1);
                if (spinor == 1 && gx == xg) cover++;
            }
            yield return new(norm, proper / 2, cover, mask);
        }
    }
}
