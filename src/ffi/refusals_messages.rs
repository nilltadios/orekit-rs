//! Questions of `super::refusals` about the frames and satellites that messages name.
use super::refusals::Words;
use super::Context;
use crate::ccsds::{frame_text, launch, Center, FrameKind, FrameName, Names};
use crate::errors::Error;
use crate::frames::Tree;
use crate::math::Vector3;

pub(super) fn answer(ctx: &Context, name: &str, mut q: Words) -> Result<(), Error> {
    let mut tree = Tree::new(&ctx.earth.utc);
    match name {
        "message frame" => {
            let (known, name, center) = (q.whole() != 0, frame(&mut q), q.text());
            let center = Some(center).filter(|c| !c.is_empty()).map(Center::new);
            let mut names = Names::new(known.then_some(&ctx.earth), None);
            if known { names.centered(&mut tree, center.as_ref(), Some(&name)) } else { names.frame(&mut tree, Some(&name)) }.map(|_| ())
        }
        "message change" => {
            let (from, to, over, date) = (frame(&mut q), frame(&mut q), frame(&mut q), q.date());
            let (names, state) = (Names::new(Some(&ctx.earth), None), [q.vector(), q.vector(), Vector3::new(0.0, 0.0, 0.0)]);
            let pivot = names.frame(&mut tree, Some(&over))?;
            names.transform(&mut tree, [&from, &to], pivot, date, || state).map(|_| ())
        }
        _ => launch(q.text()).map(|_| ()),
    }
}

/// A frame as in a message.
fn frame(q: &mut Words) -> FrameName { FrameName::read(frame_text(q.text()), &[FrameKind::Celestial, FrameKind::Orbit, FrameKind::Spacecraft]) }
