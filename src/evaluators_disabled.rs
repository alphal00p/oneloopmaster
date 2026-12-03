//! Preserve the SymJIT API in a build without native code generation, so that
//! callers receive a configuration error rather than an interpreter in its place.
use crate::ScalarIntegral;
use std::convert::Infallible;
use symbolica::{
    domains::{float::Complex, rational::Rational},
    evaluate::ExpressionEvaluator,
};

type C = Complex<f64>;

/// The error of every SymJIT entry point of this build. `EvaluationBackend::Native`
/// is the ahead-of-time Rust backend, which the `wasm` configuration keeps.
fn unavailable<T>() -> Result<T, String> {
    Err("SymJIT requires the native Cargo feature (Symbolica's native code generation) and this build selects wasm; use EvaluationBackend::Native (Cargo feature generated-evaluators) or EvaluationBackend::Expression".into())
}

/// Fails before a caller prepares expressions for SymJIT.
pub(crate) fn available() -> Result<(), String> {
    unavailable()
}

/// No SymJIT configuration can be overridden in this build.
pub(crate) fn portable_environment() -> Result<(), String> {
    Ok(())
}

/// The SymJIT evaluator requires the `native` Cargo feature.
/// Without it, every constructor returns an error; the expression evaluators
/// of [`crate::OneLoopExpressions`] interpret the same expressions.
#[derive(Clone)]
pub struct JitEvaluator {
    unavailable: Infallible,
}

impl JitEvaluator {
    pub(crate) fn compile(
        _exact: &ExpressionEvaluator<Complex<Rational>>,
        _inputs: usize,
        _outputs: usize,
    ) -> Result<Self, String> {
        unavailable()
    }

    pub fn input_count(&self) -> usize {
        match self.unavailable {}
    }

    pub fn output_count(&self) -> usize {
        match self.unavailable {}
    }

    pub fn evaluate(&mut self, _args: &[C], _output: &mut [C]) -> Result<(), String> {
        match self.unavailable {}
    }

    pub fn evaluate_batch(
        &mut self,
        _args: &[C],
        _output: &mut [C],
        _rows: usize,
    ) -> Result<(), String> {
        match self.unavailable {}
    }

    pub fn to_bytes(&self) -> Result<Vec<u8>, String> {
        match self.unavailable {}
    }

    pub fn from_bytes(_data: &[u8]) -> Result<Self, String> {
        unavailable()
    }
}

/// The SymJIT scalar family evaluator requires the `native` Cargo feature.
/// Without it, every constructor returns an error; use
/// [`crate::NativeEvaluator`] or [`crate::evaluate_with_backend`] instead.
#[derive(Clone)]
pub struct ScalarEvaluator {
    unavailable: Infallible,
}

impl ScalarEvaluator {
    pub fn prebuilt(_family: ScalarIntegral) -> Result<Self, String> {
        unavailable()
    }

    pub fn cached(_family: ScalarIntegral) -> Result<Self, String> {
        unavailable()
    }

    pub fn rebuild(_family: ScalarIntegral) -> Result<Self, String> {
        unavailable()
    }

    pub fn family(&self) -> ScalarIntegral {
        match self.unavailable {}
    }

    pub fn evaluate(&mut self, _args: &[C], _output: &mut [C]) -> Result<(), String> {
        match self.unavailable {}
    }

    pub fn evaluate_batch(
        &mut self,
        _args: &[C],
        _output: &mut [C],
        _rows: usize,
    ) -> Result<(), String> {
        match self.unavailable {}
    }

    pub fn to_bytes(&self) -> Result<Vec<u8>, String> {
        match self.unavailable {}
    }

    pub fn from_bytes(_family: ScalarIntegral, _bytes: &[u8]) -> Result<Self, String> {
        unavailable()
    }
}

/// There is no SymJIT cache to prepare in this build.
pub(crate) fn initialize_all() -> Result<(), String> {
    Ok(())
}

pub fn evaluate_batch(
    _family: ScalarIntegral,
    _args: &[C],
    _output: &mut [C],
    _rows: usize,
) -> Result<(), String> {
    unavailable()
}

/// The shared SymJIT evaluators require the `native` Cargo feature.
pub fn rebuild_cached_evaluator(_family: ScalarIntegral) -> Result<(), String> {
    unavailable()
}
