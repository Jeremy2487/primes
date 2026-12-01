import Lake
open Lake DSL

package «subsqrt-sieve» where
  version := v!"0.1.0"

@[default_target]
lean_lib «SubsqrtSieve» where
  roots := #[`SubsqrtSieve]
