//! Changes of frame with derivatives can have ten kilobytes, and a frame that hangs on others, or a law that looks through them, needs one at each level. So the functions
//! that go on to another level keep them on the heap, and compute in functions of their own, whose stack is free again before the next level begins.

/// Computes something in a function of its own. It must not go on to another frame or law, whose stack would come on top.
#[inline(never)]
pub(crate) fn apart<R>(compute: impl FnOnce() -> R) -> R { compute() }

/// The same for something that stays on the heap.
#[inline(never)]
pub(crate) fn boxed<R>(compute: impl FnOnce() -> R) -> Box<R> { Box::new(compute()) }

/// The same for something that there may not be.
#[inline(never)]
pub(crate) fn boxed_some<R>(compute: impl FnOnce() -> Option<R>) -> Option<Box<R>> { compute().map(Box::new) }

/// The same for something that can go wrong.
#[inline(never)]
pub(crate) fn boxed_ok<R, E>(compute: impl FnOnce() -> Result<R, E>) -> Result<Box<R>, E> { compute().map(Box::new) }
