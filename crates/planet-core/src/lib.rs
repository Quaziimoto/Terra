//! Core library for the TERRA persistent planet simulation.

pub mod persist;
pub mod protocol;
pub mod terrain;
pub mod world;

pub use protocol::*;
pub use world::{calendar, date_label, World};
