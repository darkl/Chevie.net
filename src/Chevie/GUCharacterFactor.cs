namespace Chevie;

/// <summary>One dual signed Frobenius orbit and its partition in a GU irreducible character label.</summary>
/// <remarks>The partition labels a unipotent character of the dual centralizer factor.
/// Its parts must already be in nonincreasing order. <see cref="GUPrimary"/> accepts the
/// independent Jordan block sizes on the class in any order.</remarks>
public sealed class GUCharacterFactor
{
    internal TypeADualFactor Data { get; }

    /// <summary>The name of a formal multiplicative character of exact signed Frobenius period <see cref="Degree"/>.</summary>
    public string Character => Data.Character;

    /// <summary>The declared exact length of the dual orbit under multiplication by −q on exponents.</summary>
    public int Degree => Data.Degree;

    /// <summary>The order q^d − (−1)^d of the cyclic character group for this orbit.</summary>
    public LaurentPolynomial Modulus => LaurentPolynomial.Variable.Pow(Degree) - (Degree % 2 == 0 ? 1 : -1);

    /// <summary>The nonincreasing row partition in the dual centralizer.</summary>
    public IReadOnlyList<int> Partition => Data.Partition;

    /// <summary>The sum of the parts. This factor contributes degree times multiplicity to n.</summary>
    public int Multiplicity => Data.Multiplicity;

    /// <summary>Copies a dual partition and validates its order.</summary>
    /// <param name="character">An identifier for the dual orbit, using the same naming rules as <see cref="GUPrimary"/>.</param>
    /// <param name="degree">Positive orbit length.</param>
    /// <param name="partition">Positive parts supplied in nonincreasing order.</param>
    /// <exception cref="ArgumentNullException">The character name or partition is null.</exception>
    /// <exception cref="ArgumentException">The name is invalid or the partition is empty or out of order.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The degree or any part is nonpositive.</exception>
    public GUCharacterFactor(string character, int degree, params int[] partition) =>
        Data = new(character, degree, partition);
}
