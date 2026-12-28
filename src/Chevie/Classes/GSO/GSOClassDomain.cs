using System.Numerics;

namespace Chevie;

// Retain the GSO entry points while sharing the full orthogonal marked-root validator.
internal static class GSOClassDomain
{
    internal static void Validate(GSOJordanClass label, BigInteger q, IReadOnlyDictionary<string, Rational> eigenvalues) =>
        _ = Marked(label, q, eigenvalues);

    internal static IReadOnlyDictionary<string, Rational> Marked(GSOJordanClass label, BigInteger q,
        IReadOnlyDictionary<string, Rational> eigenvalues) => OrthogonalSimilitudeDomain.Marked(q, label.Catalog.QMod4,
            label.Catalog.MultiplierSquareClass, label.Inputs, label.Primary, label.SelfDualFixed, label.FullScalarOrder, eigenvalues);
}
