using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Lists attainable determinant branches of a named special, projective image or adjoint group.</summary>
    /// <param name="group">The named type A group. PSL and PSU retain the special group's lift.</param>
    /// <param name="dimension">Positive natural dimension n.</param>
    /// <returns>Branch descriptors in increasing field index, independent of any character or class.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The group is unknown or the dimension is nonpositive.</exception>
    public static IReadOnlyList<TypeAFieldBranch> TypeABranches(TypeAGroup group, int dimension)
    {
        if (!Enum.IsDefined(group)) throw new ArgumentOutOfRangeException(nameof(group));
        var form = group is TypeAGroup.SU or TypeAGroup.PSU or TypeAGroup.PGU ? TypeAForm.Unitary : TypeAForm.Linear;
        var order = group is TypeAGroup.PGL or TypeAGroup.PGU ? dimension : 1;
        return Branches(new(group, form, dimension, order));
    }

    /// <summary>Lists determinant branches for a type A central quotient with an optional central torus.</summary>
    /// <param name="form">Linear or unitary action on the derived group.</param>
    /// <param name="dimension">Positive natural dimension n.</param>
    /// <param name="kernelOrder">Order m of the kernel, a positive divisor of n.</param>
    /// <param name="kernelCoordinates">Attachment vector b in the torus basis. Defaults to zero.</param>
    /// <param name="frobenius">Integral finite-order matrix M acting on columns. Defaults to the identity.</param>
    /// <returns>The branches for which the order of M b − ε b modulo m is killed by the characteristic.</returns>
    /// <exception cref="ArgumentException">The dimensions or kernel are incompatible, the action has
    /// no order through 1024, or the required prime part has several prime divisors.</exception>
    public static IReadOnlyList<TypeAFieldBranch> TypeABranches(TypeAForm form, int dimension, int kernelOrder,
        IReadOnlyList<BigInteger>? kernelCoordinates = null, IReadOnlyList<IReadOnlyList<int>>? frobenius = null) =>
        Branches(new(null, form, dimension, kernelOrder, kernelCoordinates, frobenius));

    // selection/type-a/Branches.ts (MIT, see PROVENANCE.md). An odd index
    // requires characteristic two. The central attachment can force a prime
    // independently. In either case scan the finite power orbit just once.
    private static IReadOnlyList<TypeAFieldBranch> Branches(TypeAPresentation input)
    {
        var modulus = 2L * input.Dimension;
        var prime = input.RequiredPrimePart == 1 ? 2 : (int)PrimePower.Validate(input.RequiredPrimePart).Characteristic;
        var indices = new SortedSet<long>();
        var seen = new HashSet<long>();
        for (long power = prime % modulus; seen.Add(power); power = power * prime % modulus)
            indices.Add((long)BigInteger.GreatestCommonDivisor(modulus, power - input.Step));

        // With unrestricted odd characteristic every even divisor is attainable.
        if (input.RequiredPrimePart == 1)
        {
            for (long d = 1; d * d <= input.Dimension; d++)
            {
                if (input.Dimension % d != 0) continue;
                indices.Add(2 * d);
                indices.Add(modulus / d);
            }
        }

        return Array.AsReadOnly(indices.Select(index => new TypeAFieldBranch(input, index,
            input.RequiredPrimePart == 1 && index % 2 == 0 ? null : prime)).ToArray());
    }
}
