"""Numeric API coverage for wheels with and without generated evaluators."""
from decimal import Decimal
import unittest

from test_api import family_selector, on_symbolica_thread, tearDownModule  # noqa: F401


class BuildFeatures(unittest.TestCase):
    def test_auto_backend_and_explicit_native_availability(self):
        def check(module):
            def components(values):
                return [(z.real, z.imag) for z in values]

            self.assertIn(module.DEFAULT_BACKEND, ("native", "expression"))
            self.assertIn(module.AVAILABLE_BACKENDS, [
                built + ("expression",) for built in ((), ("native",), ("symjit",), ("native", "symjit"))
            ])
            self.assertEqual("native" in module.AVAILABLE_BACKENDS, module.DEFAULT_BACKEND == "native")
            family = family_selector(module, "A0")
            for digits, point in [(16, [2, 1]), (80, [Decimal(2), Decimal(1)])]:
                evaluator = module.Evaluator(family, prec=digits)
                self.assertEqual(evaluator.backend, "auto")
                result = evaluator.evaluate(point)
                self.assertEqual(result[1].real, 2)
                self.assertEqual(result[1].imag, 0)
                self.assertEqual(components(evaluator.evaluate_batch([point])[0]), components(result))
                if module.DEFAULT_BACKEND == "native":
                    native = module.Evaluator(family, prec=digits, backend="native")
                    self.assertEqual(components(native.evaluate(point)), components(result))
                else:
                    with self.assertRaisesRegex(ValueError, "generated-evaluators"):
                        module.Evaluator(family, prec=digits, backend="native")
                    with self.assertRaisesRegex(ValueError, "generated-evaluators"):
                        module.a0(*point, prec=digits, backend="native")
            if "symjit" in module.AVAILABLE_BACKENDS:
                # The compact build still supports an explicitly requested JIT.
                self.assertEqual(module.a0(2, 1, backend="symjit")[1], 2)
            else:
                # Without the native Cargo feature every entry point names that
                # feature and this backend, in binary64 and in arbitrary precision.
                evaluator = module.Evaluator(family)
                for request in (
                    lambda: module.a0(2, 1, backend="symjit"),
                    lambda: module.a0(2, 1, rebuild=True, backend="symjit"),
                    lambda: module.a0(Decimal(2), 1, prec=80, backend="symjit"),
                    lambda: module.Evaluator(family, backend="symjit"),
                    lambda: module.Evaluator(family, prec=80, backend="symjit"),
                    lambda: evaluator.evaluate([2, 1], backend="symjit"),
                    lambda: evaluator.evaluate_batch([[2, 1]], backend="symjit"),
                ):
                    with self.assertRaisesRegex(ValueError, "^backend='symjit' requires the native Cargo feature"):
                        request()
                self.assertEqual(evaluator.evaluate([2, 1])[1], 2)

        on_symbolica_thread(check)
