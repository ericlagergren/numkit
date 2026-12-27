//! Adapt numkit's existing binary codec to a byte slice. A format change
//! away from serialize_bytes must fail instead of changing the archive.
use serde::{
    Serialize, Serializer,
    de::value::Error,
    ser::{Error as _, Impossible},
};

pub(super) struct Capture<F>(pub F);

macro_rules! unsupported {
    ($($method:ident ($($arg:ty),*) $(-> $output:ident)?;)+) => {$(
        fn $method(self, $(_: $arg),*) -> Result<unsupported!(@ty $($output)?), Error> {
            Err(Error::custom("expected a numeric byte string"))
        }
    )+};
    (@ty) => { Self::Ok };
    (@ty $output:ident) => { Self::$output };
}

impl<F, R> Serializer for Capture<F>
where
    F: FnOnce(&[u8]) -> Result<R, Error>,
{
    type Ok = R;
    type Error = Error;
    type SerializeSeq = Impossible<R, Error>;
    type SerializeMap = Impossible<R, Error>;
    type SerializeTuple = Impossible<R, Error>;
    type SerializeTupleStruct = Impossible<R, Error>;
    type SerializeTupleVariant = Impossible<R, Error>;
    type SerializeStruct = Impossible<R, Error>;
    type SerializeStructVariant = Impossible<R, Error>;

    fn is_human_readable(&self) -> bool {
        false
    }

    fn serialize_bytes(self, bytes: &[u8]) -> Result<R, Error> {
        (self.0)(bytes)
    }

    fn serialize_some<T: ?Sized + Serialize>(self, _: &T) -> Result<R, Error> {
        self.serialize_none()
    }

    fn serialize_newtype_struct<T: ?Sized + Serialize>(
        self,
        _: &'static str,
        _: &T,
    ) -> Result<R, Error> {
        self.serialize_none()
    }

    fn serialize_newtype_variant<T: ?Sized + Serialize>(
        self,
        _: &'static str,
        _: u32,
        _: &'static str,
        _: &T,
    ) -> Result<R, Error> {
        self.serialize_none()
    }

    unsupported! {
        serialize_bool(bool);
        serialize_i8(i8);
        serialize_i16(i16);
        serialize_i32(i32);
        serialize_i64(i64);
        serialize_u8(u8);
        serialize_u16(u16);
        serialize_u32(u32);
        serialize_u64(u64);
        serialize_f32(f32);
        serialize_f64(f64);
        serialize_char(char);
        serialize_str(&str);
        serialize_none();
        serialize_unit();
        serialize_unit_struct(&'static str);
        serialize_unit_variant(&'static str, u32, &'static str);
        serialize_seq(Option<usize>) -> SerializeSeq;
        serialize_map(Option<usize>) -> SerializeMap;
        serialize_tuple(usize) -> SerializeTuple;
        serialize_tuple_struct(&'static str, usize) -> SerializeTupleStruct;
        serialize_tuple_variant(&'static str, u32, &'static str, usize) -> SerializeTupleVariant;
        serialize_struct(&'static str, usize) -> SerializeStruct;
        serialize_struct_variant(&'static str, u32, &'static str, usize) -> SerializeStructVariant;
    }
}
