using System.Numerics;

namespace Chevie;

/// <summary>Immutable integral coordinates in a basis of simple roots.</summary>
public sealed class Root : IEquatable<Root>
{
    private readonly BigInteger[] coefficients;
    public int Rank => coefficients.Length;
    public BigInteger this[int index] => coefficients[index];
    public BigInteger Height => coefficients.Aggregate(BigInteger.Zero, (sum, c) => sum + c);
    public bool IsPositive => coefficients.All(c => c.Sign >= 0) && coefficients.Any(c => c.Sign > 0);
    public Root(params BigInteger[] coefficients)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        this.coefficients = coefficients.ToArray();
    }
    public BigInteger[] ToArray() => coefficients.ToArray();
    public bool Equals(Root? other) => other is not null && coefficients.SequenceEqual(other.coefficients);
    public override bool Equals(object? obj) => obj is Root other && Equals(other);
    public override int GetHashCode()
    {
        var hash = new HashCode();
        foreach (var c in coefficients) hash.Add(c);
        return hash.ToHashCode();
    }
    public override string ToString() => "[" + string.Join(", ", coefficients) + "]";
    public static Root operator -(Root root) => new(root.coefficients.Select(c => -c).ToArray());
}
