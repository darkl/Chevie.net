namespace Chevie;

/// <summary>Jordan blocks at one named Frobenius orbit of nonzero eigenvalues in GL.</summary>
public sealed class GLPrimary
{
    internal TypeAPrimary Data { get; }

    /// <summary>The case-sensitive name of a representative of the orbit.</summary>
    public string Orbit => Data.Orbit;

    /// <summary>The declared exact Frobenius period of the representative.</summary>
    public int Degree => Data.Degree;

    /// <summary>Jordan block sizes at each eigenvalue in the orbit, in nonincreasing order.</summary>
    public IReadOnlyList<int> Partition => Data.Partition;

    /// <summary>The sum of the block sizes at a single eigenvalue.</summary>
    public int Multiplicity => Data.Multiplicity;

    /// <summary>Names an orbit and copies its partition, accepting block sizes in any order.</summary>
    /// <param name="orbit">An identifier starting with a letter or underscore, followed by letters, numbers or underscores.</param>
    /// <param name="degree">The positive length of the orbit.</param>
    /// <param name="partition">One or more positive Jordan block sizes.</param>
    /// <exception cref="ArgumentNullException">The orbit name or partition is null.</exception>
    /// <exception cref="ArgumentException">The identifier is invalid or the partition is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The degree or any part is nonpositive.</exception>
    public GLPrimary(string orbit, int degree, params int[] partition) =>
        Data = new TypeAPrimary(orbit, degree, partition);
}
