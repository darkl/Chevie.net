using System.Numerics;
using System.Runtime.CompilerServices;

namespace Chevie;

/// <summary>An immutable group element, represented by its right action on all roots.</summary>
public sealed class CoxeterElement : IEquatable<CoxeterElement>
{
    private readonly int[] permutation;
    private readonly Lazy<IReadOnlyList<int>> reducedWord;
    public CoxeterGroup Group { get; }
    public int Length { get; }
    public bool IsIdentity => Length == 0;
    public IReadOnlyList<int> RootPermutation => Array.AsReadOnly(permutation);
    /// <summary>The lexicographically smallest reduced word in zero-based generators.</summary>
    public IReadOnlyList<int> ReducedWord => reducedWord.Value;
    public BigInteger Order
    {
        get
        {
            var visited = new bool[permutation.Length];
            var order = BigInteger.One;
            for (var i = 0; i < permutation.Length; i++)
            {
                if (visited[i]) continue;
                var size = 0;
                var j = i;
                do { visited[j] = true; size++; j = permutation[j]; } while (j != i);
                order = order / BigInteger.GreatestCommonDivisor(order, size) * size;
            }
            return order;
        }
    }

    internal CoxeterElement(CoxeterGroup group, int[] permutation)
    {
        Group = group;
        this.permutation = permutation;
        Length = permutation.Take(group.PositiveRootCount).Count(image => image >= group.PositiveRootCount);
        reducedWord = new(() =>
        {
            var word = new List<int>();
            var current = this;
            while (!current.IsIdentity)
            {
                var s = Enumerable.Range(0, Group.Rank).First(s => current.permutation[s] >= Group.PositiveRootCount);
                word.Add(s);
                current = Group.Generator(s) * current;
            }
            return word.AsReadOnly();
        });
    }

    public CoxeterElement Inverse()
    {
        var inverse = new int[permutation.Length];
        for (var i = 0; i < permutation.Length; i++) inverse[permutation[i]] = i;
        return new(Group, inverse);
    }

    public CoxeterElement Pow(int exponent)
    {
        var n = (long)exponent;
        var factor = n < 0 ? Inverse() : this;
        n = Math.Abs(n);
        var result = Group.Identity;
        while (n > 0)
        {
            if ((n & 1) != 0) result *= factor;
            n >>= 1;
            if (n > 0) factor *= factor;
        }
        return result;
    }

    /// <summary>Tests the non-strict Bruhat order within this group instance using the subword property.</summary>
    public bool IsBruhatLessThanOrEqualTo(CoxeterElement other)
    {
        RequireSameGroup(this, other);
        if (Length > other.Length) return false;
        var current = this;
        foreach (var s in other.ReducedWord.Reverse())
        {
            var next = current * Group.Generator(s);
            if (next.Length < current.Length) current = next;
        }
        return current.IsIdentity;
    }

    private static void RequireSameGroup(CoxeterElement a, CoxeterElement b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (!ReferenceEquals(a.Group, b.Group)) throw new ArgumentException("Elements must belong to the same CoxeterGroup instance.");
    }
    /// <summary>Composes right actions: apply a, then b. Both elements must share a group instance.</summary>
    public static CoxeterElement operator *(CoxeterElement a, CoxeterElement b)
    {
        RequireSameGroup(a, b);
        return new(a.Group, a.permutation.Select(image => b.permutation[image]).ToArray());
    }
    public bool Equals(CoxeterElement? other) => other is not null && ReferenceEquals(Group, other.Group) && permutation.SequenceEqual(other.permutation);
    public override bool Equals(object? obj) => obj is CoxeterElement other && Equals(other);
    public override int GetHashCode()
    {
        var hash = new HashCode();
        hash.Add(RuntimeHelpers.GetHashCode(Group));
        foreach (var image in permutation) hash.Add(image);
        return hash.ToHashCode();
    }
    public override string ToString() => "[" + string.Join(", ", ReducedWord) + "]";
    public static bool operator ==(CoxeterElement? a, CoxeterElement? b) => ReferenceEquals(a, b) || (a?.Equals(b) ?? false);
    public static bool operator !=(CoxeterElement? a, CoxeterElement? b) => !(a == b);
}
