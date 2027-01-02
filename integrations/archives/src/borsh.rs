//! A Borsh `Vec<u8>` field with bounded widths enforced before reading.
use borsh::{
    BorshDeserialize, BorshSerialize,
    io::{self, Read, Write},
};

use crate::{Num, Number};

fn invalid(error: impl ToString) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error.to_string())
}

impl<T: Number> BorshSerialize for Num<T> {
    fn serialize<W: Write>(&self, writer: &mut W) -> io::Result<()> {
        self.to_bytes().map_err(invalid)?.serialize(writer)
    }
}

impl<T: Number> BorshDeserialize for Num<T> {
    fn deserialize_reader<R: Read>(reader: &mut R) -> io::Result<Self> {
        let len = u32::deserialize_reader(reader)?;
        if T::MAX_BYTES.is_some_and(|max| u64::from(len) > max as u64) {
            return Err(invalid("number exceeds archive size limit"));
        }
        let expected = usize::try_from(len).map_err(invalid)?;
        // Avoid reserving the declared size from an untrusted header.
        let mut bytes = Vec::new();
        reader.take(u64::from(len)).read_to_end(&mut bytes)?;
        if bytes.len() != expected {
            return Err(invalid("truncated numeric payload"));
        }
        Self::from_bytes(&bytes).map_err(invalid)
    }
}
