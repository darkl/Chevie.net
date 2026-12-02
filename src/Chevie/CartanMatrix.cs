using System.Numerics;

namespace Chevie;

/// <summary>An immutable finite crystallographic Cartan matrix. Infinite and non-crystallographic matrices are rejected.</summary>
public sealed class CartanMatrix
{
    private readonly int[,] entries;
    public int Rank => entries.GetLength(0);
    public int this[int row, int column] => entries[row, column];

    public CartanMatrix(int[,] entries)
    {
        ArgumentNullException.ThrowIfNull(entries);
        if (entries.GetLength(0) != entries.GetLength(1)) throw new ArgumentException("A Cartan matrix must be square.", nameof(entries));
        this.entries = (int[,])entries.Clone();
        Validate();
    }

    public int[,] ToArray() => (int[,])entries.Clone();

    public int CoxeterExponent(int first, int second)
    {
        if (first == second) { _ = entries[first, second]; return 1; }
        return new[] { 2, 3, 4, 6 }[entries[first, second] * entries[second, first]];
    }

    private void Validate()
    {
        for (var i = 0; i < Rank; i++)
        {
            if (entries[i, i] != 2) throw new ArgumentException("Cartan diagonal entries must equal two.");
            for (var j = 0; j < i; j++)
            {
                var a = entries[i, j];
                var b = entries[j, i];
                if (a > 0 || b > 0 || (a == 0) != (b == 0) || (BigInteger)a * b > 3)
                    throw new ArgumentException("Off-diagonal entries must define finite crystallographic bonds.");
            }
        }
        var scale = new Rational[Rank];
        for (var start = 0; start < Rank; start++)
        {
            if (!scale[start].IsZero) continue;
            scale[start] = 1;
            var queue = new Queue<int>();
            queue.Enqueue(start);
            while (queue.TryDequeue(out var i))
            {
                for (var j = 0; j < Rank; j++)
                {
                    if (i == j || entries[i, j] == 0) continue;
                    var expected = scale[i] * new Rational(entries[i, j], entries[j, i]);
                    if (scale[j].IsZero) { scale[j] = expected; queue.Enqueue(j); }
                    else if (scale[j] != expected) throw new ArgumentException("The Cartan matrix must be symmetrizable.");
                }
            }
        }
        // Exact symmetric elimination: positive pivots certify positive definiteness.
        var symmetric = new Rational[Rank, Rank];
        for (var i = 0; i < Rank; i++)
            for (var j = 0; j < Rank; j++) symmetric[i, j] = scale[i] * entries[i, j];
        for (var k = 0; k < Rank; k++)
        {
            if (symmetric[k, k] <= 0) throw new ArgumentException("The Cartan matrix must be of finite type (positive definite).");
            for (var i = k + 1; i < Rank; i++)
                for (var j = k + 1; j < Rank; j++)
                    symmetric[i, j] -= symmetric[i, k] * symmetric[k, j] / symmetric[k, k];
        }
    }

    public Root Reflect(Root root, int generator)
    {
        ArgumentNullException.ThrowIfNull(root);
        ArgumentOutOfRangeException.ThrowIfNegative(generator);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(generator, Rank);
        if (root.Rank != Rank) throw new ArgumentException("Root and Cartan matrix ranks must agree.", nameof(root));
        var result = root.ToArray();
        var pairing = BigInteger.Zero;
        for (var j = 0; j < Rank; j++) pairing += entries[generator, j] * root[j];
        result[generator] -= pairing;
        return new(result);
    }
}
