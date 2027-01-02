"""Generate scalar fixtures with PyArrow, using one non-null PLAIN value per page."""
from decimal import Decimal

import pyarrow as pa
import pyarrow.parquet as pq

for width, factory, precision in [
        (4, pa.decimal32, 9), (8, pa.decimal64, 18),
        (16, pa.decimal128, 38), (32, pa.decimal256, 76)]:
    for scale in [-2, 4]:
        limit = 10**(precision + min(scale, 0)) - 1
        for coefficient in [0, 127, -128, 128, -129, limit, -limit]:
            value = Decimal(f"{coefficient}e{-scale}")
            array = pa.array([value], type=factory(precision, scale))
            little = array.buffers()[1].to_pybytes()
            assert int.from_bytes(little, "little", signed=True) == coefficient
            payload = "-"
            if scale >= 0:
                stream = pa.BufferOutputStream()
                pq.write_table(pa.table({"amount": array}), stream, compression="NONE",
                               use_dictionary=False, write_statistics=False,
                               store_decimal_as_integer=True)
                buf = stream.getvalue()
                file = pq.ParquetFile(pa.BufferReader(buf))
                col = file.metadata.row_group(0).column(0)
                assert file.read().column(0).to_pylist() == [value]
                assert col.physical_type == {4: "INT32", 8: "INT64"}.get(width, "FIXED_LEN_BYTE_ARRAY")
                # A single PLAIN value ends the uncompressed column chunk.
                end = col.data_page_offset + col.total_compressed_size
                last = buf.slice(end - width, width).to_pybytes()
                assert last == (little if width <= 8 else little[::-1])
                payload = last.hex()
            print(width, precision, scale, coefficient, little.hex(), payload)
