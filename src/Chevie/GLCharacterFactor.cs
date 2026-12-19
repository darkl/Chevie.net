namespace Chevie;

/// <summary>One dual Frobenius orbit and its partition in a GL irreducible character label.</summary>
/// <remarks>The partition labels a unipotent character of the dual centralizer factor.
/// Its parts must already be in nonincreasing order. <see cref="GLPrimary"/> accepts the
/// independent Jordan block sizes on the class in any order.</remarks>
public sealed class GLCharacterFactor
{
    internal TypeADualFactor Data { get; }

    /// <summary>The name of a formal multiplicative character of exact Frobenius period <see cref="Degree"/>.</summary>
    public string Character => Data.Character;

    /// <summary>The declared exact length of the dual orbit.</summary>
    public int Degree => Data.Degree;

    /// <summary>The order q^d − 1 of the cyclic character group for this orbit.</summary>
    public LaurentPolynomial Modulus => LaurentPolynomial.Variable.Pow(Degree) - 1;

    /// <summary>The nonincreasing row partition in the dual centralizer.</summary>
    public IReadOnlyList<int> Partition => Data.Partition;

    /// <summary>The sum of the parts. This factor contributes degree times multiplicity to n.</summary>
    public int Multiplicity => Data.Multiplicity;

    /// <summary>Copies a dual partition and validates its order.</summary>
    /// <param name="character">An identifier for the dual orbit, using the same naming rules as <see cref="GLPrimary"/>.</param>
    /// <param name="degree">Positive orbit length.</param>
    /// <param name="partition">Positive parts supplied in nonincreasing order.</param>
    /// <exception cref="ArgumentNullException">The character name or partition is null.</exception>
    /// <exception cref="ArgumentException">The name is invalid or the partition is empty or out of order.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The degree or any part is nonpositive.</exception>
    public GLCharacterFactor(string character, int degree, params int[] partition) =>
        Data = new(character, degree, partition);
}
