namespace Chevie;

/// <summary>Jordan blocks at one orbit of nonzero eigenvalues under x ↦ x^(−q) in GU(n, q).</summary>
public sealed class GUPrimary
{
    internal TypeAPrimary Data { get; }

    /// <summary>The case-sensitive name of a representative of the orbit.</summary>
    public string Orbit => Data.Orbit;

    /// <summary>The declared exact period under x ↦ x^(−q).</summary>
    public int Degree => Data.Degree;

    /// <summary>Degree of the declared containing field over F_q, equal to d for even periods and 2d for odd periods.</summary>
    public long FieldDegree => ContainingFieldDegree(Degree);

    internal static long ContainingFieldDegree(int period) => period % 2 == 0 ? period : 2L * period;

    /// <summary>For odd period d, the representative must have norm one to F_(q^d). For even d this is null.</summary>
    public int? NormToDegree => Degree % 2 == 0 ? null : Degree;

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
    public GUPrimary(string orbit, int degree, params int[] partition) =>
        Data = new TypeAPrimary(orbit, degree, partition);
}
