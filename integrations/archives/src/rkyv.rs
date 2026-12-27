//! Archive only the public numeric bytes. Checked rkyv access verifies
//! their location. Deserializing a number verifies its value as well.
use rkyv::{
    Archive, Deserialize, Place, Serialize,
    rancor::{Fallible, ResultExt as _, Source},
    ser::{Allocator, Writer},
    vec::{ArchivedVec, VecResolver},
};

use crate::{Num, Number};

impl<T: Number> Archive for Num<T> {
    type Archived = ArchivedVec<u8>;
    type Resolver = (usize, VecResolver);

    fn resolve(&self, (len, resolver): Self::Resolver, out: Place<Self::Archived>) {
        ArchivedVec::resolve_from_len(len, resolver, out);
    }
}

impl<T: Number, S> Serialize<S> for Num<T>
where
    S: Fallible + Allocator + Writer + ?Sized,
    S::Error: Source,
{
    fn serialize(&self, serializer: &mut S) -> Result<Self::Resolver, S::Error> {
        let bytes = self.to_bytes().into_error()?;
        let resolver = ArchivedVec::<u8>::serialize_from_slice(&bytes, serializer)?;
        Ok((bytes.len(), resolver))
    }
}

impl<T: Number, D> Deserialize<Num<T>, D> for ArchivedVec<u8>
where
    D: Fallible + ?Sized,
    D::Error: Source,
{
    fn deserialize(&self, _: &mut D) -> Result<Num<T>, D::Error> {
        Num::from_bytes(self.as_slice()).into_error()
    }
}
