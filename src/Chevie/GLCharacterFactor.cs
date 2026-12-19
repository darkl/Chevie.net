namespace Chevie;

/// <summary>One dual Frobenius orbit and its partition in a GL irreducible character label.</summary>
/// <remarks>The partition labels a unipotent character of the dual centralizer factor.
/// It is independent of the Jordan block sizes on the class being evaluated.</remarks>
public sealed class GLCharacterFactor
{
    /// <summary>The name of a formal multiplicative character of exact Frobenius period <see cref="Degree"/>.</summary>
    public string Character { get; }

    /// <summary>The length of the dual orbit.</summary>
    public int Degree { get; }

    /// <summary>The order q^d − 1 of the cyclic character group for this orbit.</summary>
    public LaurentPolynomial Modulus => LaurentPolynomial.Variable.Pow(Degree) - 1;

    /// <summary>The nonincreasing row partition in the dual centralizer.</summary>
    public IReadOnlyList<int> Partition { get; }

    /// <summary>The sum of the parts. This factor contributes degree times multiplicity to n.</summary>
    public int Multiplicity { get; }

    /// <summary>Copies a dual partition and validates its order.</summary>
    /// <param name="character">A distinct identifier for the dual orbit representative.</param>
    /// <param name="degree">Positive orbit length.</param>
    /// <param name="partition">Positive parts supplied in nonincreasing order.</param>
    public GLCharacterFactor(string character, int degree, params int[] partition)
    {
        ArgumentNullException.ThrowIfNull(character);
        GLPrimary.ValidateIdentifier(character, nameof(character));
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        ArgumentNullException.ThrowIfNull(partition);
        if (partition.Length == 0) throw new ArgumentException("A dual partition cannot be empty.", nameof(partition));
        var parts = partition.ToArray();
        for (var i = 0; i < parts.Length; i++)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(parts[i], 1, nameof(partition));
            if (i > 0 && parts[i] > parts[i - 1])
                throw new ArgumentException("Supply the dual partition in nonincreasing order.", nameof(partition));
        }
        Character = character;
        Degree = degree;
        Partition = Array.AsReadOnly(parts);
        Multiplicity = parts.Sum();
    }
}
