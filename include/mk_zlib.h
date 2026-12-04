/* zlib (RFC 1950), DEFLATE (RFC 1951) and gzip (RFC 1952) streams: decoding and encoding, Adler-32 and CRC-32.

   Output goes to an mk_zlib_out the caller owns: p, len and cap, and grow. With grow NULL, p holds cap bytes and
   never moves (mk_zlib_fixed). Otherwise grow(ctx, p, size) is called, as realloc is, for a buffer of at least size
   bytes holding the first len; it returns the new buffer, or NULL to refuse, leaving p as it was. mk_zlib_realloc
   is such a call on realloc, for a caller that wants the heap. Nothing else allocates. Every call appends after
   out->len, leaves the bytes before it alone, and returns 0, MK_ZLIB_BAD (-1: the input is not a valid stream, or
   its output would pass the caller's max) or MK_ZLIB_ROOM (-2: out had no room, or grow refused).

   Decoding (mk_zlib_inflate, mk_zlib_inflate_raw, mk_zlib_gunzip) reads one stream from the start of in[0..n) and
   appends at most max bytes. With used, *used is the stream's length in bytes and the input may go on past it;
   without (NULL), the stream must end exactly at n. out->len ends after the decoded bytes, followed by a zero byte
   that out->len does not count: a fixed out needs one byte more than the output. On a refusal out may hold part of
   the output. Refused: a zlib header whose method is not 8, whose window is over 32 KiB, whose check bits fail or
   which asks for a preset dictionary; a gzip header whose method is not 8 or which sets a reserved flag, or whose
   header CRC (when present) fails; a block type 3; a stored block whose length and its complement disagree; a code
   set the decoder's comment below refuses; a distance past the start of this stream's output; an Adler-32, CRC-32
   or length trailer that does not match; input that ends inside the stream; output past max.

   Encoding (mk_zlib_compress, mk_zlib_deflate, mk_zlib_gzip) finds matches through hash chains over the 32 KiB
   window with one step of lazy matching, then sends each block of up to 16384 symbols as stored, fixed or dynamic
   Huffman, whichever is shortest; its work space is the caller's mk_zlib_work (about 350 KiB). mk_zlib_store
   writes a zlib stream of stored blocks and needs none. mk_zlib_bound(n) is room enough for any of them. A
   refused encoding leaves out->len where it was. The gzip header has no name and time 0, so equal input gives
   equal bytes.

   No state lives outside the caller's arguments: calls on separate outputs may run at once on any threads. */
#ifndef MK_ZLIB_H
#define MK_ZLIB_H
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { MK_ZLIB_BAD = -1, MK_ZLIB_ROOM = -2 };

typedef void *(*mk_zlib_grow_fn)(void *ctx, void *p, size_t size);
typedef struct mk_zlib_out {
	unsigned char *p;
	size_t len, cap;
	mk_zlib_grow_fn grow;
	void *ctx;
} mk_zlib_out;

/* A fixed output: dst's cap bytes, empty. */
static inline mk_zlib_out mk_zlib_fixed(void *dst, size_t cap)
{
	mk_zlib_out o = { (unsigned char *)dst, 0, cap, NULL, NULL };

	return o;
}

/* A grow call on the heap (realloc); the caller frees out->p. */
static inline void *mk_zlib_realloc(void *ctx, void *p, size_t size)
{
	(void)ctx;
	return realloc(p, size);
}

/* Adler-32 (RFC 1950 section 8.2) of p[0..n). */
static inline uint32_t mk_zlib_adler32(const void *data, size_t n)
{
	const unsigned char *p = (const unsigned char *)data;
	uint32_t a = 1, b = 0;

	while (n) {
		size_t chunk = n < 5552 ? n : 5552;

		n -= chunk;
		while (chunk--) {
			a += *p++;
			b += a;
		}
		a %= 65521;
#if defined(MK_MUTATE) && MK_MUTATE == 4074
		b %= 65520;
#else
		b %= 65521;
#endif
	}
	return b << 16 | a;
}

/*
 * CRC-32 as zlib, gzip and zip use it (reflected, polynomial 0xedb88320), carried on from crc over p[0..n); start
 * with 0. Eight bytes a step through eight tables ("slicing by 8": Kounavis and Berry, 2005, "A Systematic Approach
 * to Building High Performance Software-Based CRC Generators"), the bytes taken little-endian. The tables are
 * constants that test/gen_zlib.c writes.
 */
static inline uint32_t mk_zlib_crc32(uint32_t crc, const void *d, size_t n)
{
	static const uint32_t t[8][256] = {
		{
			0x00000000, 0x77073096, 0xee0e612c, 0x990951ba, 0x076dc419, 0x706af48f, 0xe963a535, 0x9e6495a3,
			0x0edb8832, 0x79dcb8a4, 0xe0d5e91e, 0x97d2d988, 0x09b64c2b, 0x7eb17cbd, 0xe7b82d07, 0x90bf1d91,
			0x1db71064, 0x6ab020f2, 0xf3b97148, 0x84be41de, 0x1adad47d, 0x6ddde4eb, 0xf4d4b551, 0x83d385c7,
			0x136c9856, 0x646ba8c0, 0xfd62f97a, 0x8a65c9ec, 0x14015c4f, 0x63066cd9, 0xfa0f3d63, 0x8d080df5,
			0x3b6e20c8, 0x4c69105e, 0xd56041e4, 0xa2677172, 0x3c03e4d1, 0x4b04d447, 0xd20d85fd, 0xa50ab56b,
			0x35b5a8fa, 0x42b2986c, 0xdbbbc9d6, 0xacbcf940, 0x32d86ce3, 0x45df5c75, 0xdcd60dcf, 0xabd13d59,
			0x26d930ac, 0x51de003a, 0xc8d75180, 0xbfd06116, 0x21b4f4b5, 0x56b3c423, 0xcfba9599, 0xb8bda50f,
			0x2802b89e, 0x5f058808, 0xc60cd9b2, 0xb10be924, 0x2f6f7c87, 0x58684c11, 0xc1611dab, 0xb6662d3d,
			0x76dc4190, 0x01db7106, 0x98d220bc, 0xefd5102a, 0x71b18589, 0x06b6b51f, 0x9fbfe4a5, 0xe8b8d433,
			0x7807c9a2, 0x0f00f934, 0x9609a88e, 0xe10e9818, 0x7f6a0dbb, 0x086d3d2d, 0x91646c97, 0xe6635c01,
			0x6b6b51f4, 0x1c6c6162, 0x856530d8, 0xf262004e, 0x6c0695ed, 0x1b01a57b, 0x8208f4c1, 0xf50fc457,
			0x65b0d9c6, 0x12b7e950, 0x8bbeb8ea, 0xfcb9887c, 0x62dd1ddf, 0x15da2d49, 0x8cd37cf3, 0xfbd44c65,
			0x4db26158, 0x3ab551ce, 0xa3bc0074, 0xd4bb30e2, 0x4adfa541, 0x3dd895d7, 0xa4d1c46d, 0xd3d6f4fb,
			0x4369e96a, 0x346ed9fc, 0xad678846, 0xda60b8d0, 0x44042d73, 0x33031de5, 0xaa0a4c5f, 0xdd0d7cc9,
			0x5005713c, 0x270241aa, 0xbe0b1010, 0xc90c2086, 0x5768b525, 0x206f85b3, 0xb966d409, 0xce61e49f,
			0x5edef90e, 0x29d9c998, 0xb0d09822, 0xc7d7a8b4, 0x59b33d17, 0x2eb40d81, 0xb7bd5c3b, 0xc0ba6cad,
			0xedb88320, 0x9abfb3b6, 0x03b6e20c, 0x74b1d29a, 0xead54739, 0x9dd277af, 0x04db2615, 0x73dc1683,
			0xe3630b12, 0x94643b84, 0x0d6d6a3e, 0x7a6a5aa8, 0xe40ecf0b, 0x9309ff9d, 0x0a00ae27, 0x7d079eb1,
			0xf00f9344, 0x8708a3d2, 0x1e01f268, 0x6906c2fe, 0xf762575d, 0x806567cb, 0x196c3671, 0x6e6b06e7,
			0xfed41b76, 0x89d32be0, 0x10da7a5a, 0x67dd4acc, 0xf9b9df6f, 0x8ebeeff9, 0x17b7be43, 0x60b08ed5,
			0xd6d6a3e8, 0xa1d1937e, 0x38d8c2c4, 0x4fdff252, 0xd1bb67f1, 0xa6bc5767, 0x3fb506dd, 0x48b2364b,
			0xd80d2bda, 0xaf0a1b4c, 0x36034af6, 0x41047a60, 0xdf60efc3, 0xa867df55, 0x316e8eef, 0x4669be79,
			0xcb61b38c, 0xbc66831a, 0x256fd2a0, 0x5268e236, 0xcc0c7795, 0xbb0b4703, 0x220216b9, 0x5505262f,
			0xc5ba3bbe, 0xb2bd0b28, 0x2bb45a92, 0x5cb36a04, 0xc2d7ffa7, 0xb5d0cf31, 0x2cd99e8b, 0x5bdeae1d,
			0x9b64c2b0, 0xec63f226, 0x756aa39c, 0x026d930a, 0x9c0906a9, 0xeb0e363f, 0x72076785, 0x05005713,
			0x95bf4a82, 0xe2b87a14, 0x7bb12bae, 0x0cb61b38, 0x92d28e9b, 0xe5d5be0d, 0x7cdcefb7, 0x0bdbdf21,
			0x86d3d2d4, 0xf1d4e242, 0x68ddb3f8, 0x1fda836e, 0x81be16cd, 0xf6b9265b, 0x6fb077e1, 0x18b74777,
			0x88085ae6, 0xff0f6a70, 0x66063bca, 0x11010b5c, 0x8f659eff, 0xf862ae69, 0x616bffd3, 0x166ccf45,
			0xa00ae278, 0xd70dd2ee, 0x4e048354, 0x3903b3c2, 0xa7672661, 0xd06016f7, 0x4969474d, 0x3e6e77db,
			0xaed16a4a, 0xd9d65adc, 0x40df0b66, 0x37d83bf0, 0xa9bcae53, 0xdebb9ec5, 0x47b2cf7f, 0x30b5ffe9,
			0xbdbdf21c, 0xcabac28a, 0x53b39330, 0x24b4a3a6, 0xbad03605, 0xcdd70693, 0x54de5729, 0x23d967bf,
			0xb3667a2e, 0xc4614ab8, 0x5d681b02, 0x2a6f2b94, 0xb40bbe37, 0xc30c8ea1, 0x5a05df1b, 0x2d02ef8d,
		},
		{
			0x00000000, 0x191b3141, 0x32366282, 0x2b2d53c3, 0x646cc504, 0x7d77f445, 0x565aa786, 0x4f4196c7,
			0xc8d98a08, 0xd1c2bb49, 0xfaefe88a, 0xe3f4d9cb, 0xacb54f0c, 0xb5ae7e4d, 0x9e832d8e, 0x87981ccf,
			0x4ac21251, 0x53d92310, 0x78f470d3, 0x61ef4192, 0x2eaed755, 0x37b5e614, 0x1c98b5d7, 0x05838496,
			0x821b9859, 0x9b00a918, 0xb02dfadb, 0xa936cb9a, 0xe6775d5d, 0xff6c6c1c, 0xd4413fdf, 0xcd5a0e9e,
			0x958424a2, 0x8c9f15e3, 0xa7b24620, 0xbea97761, 0xf1e8e1a6, 0xe8f3d0e7, 0xc3de8324, 0xdac5b265,
			0x5d5daeaa, 0x44469feb, 0x6f6bcc28, 0x7670fd69, 0x39316bae, 0x202a5aef, 0x0b07092c, 0x121c386d,
			0xdf4636f3, 0xc65d07b2, 0xed705471, 0xf46b6530, 0xbb2af3f7, 0xa231c2b6, 0x891c9175, 0x9007a034,
			0x179fbcfb, 0x0e848dba, 0x25a9de79, 0x3cb2ef38, 0x73f379ff, 0x6ae848be, 0x41c51b7d, 0x58de2a3c,
			0xf0794f05, 0xe9627e44, 0xc24f2d87, 0xdb541cc6, 0x94158a01, 0x8d0ebb40, 0xa623e883, 0xbf38d9c2,
			0x38a0c50d, 0x21bbf44c, 0x0a96a78f, 0x138d96ce, 0x5ccc0009, 0x45d73148, 0x6efa628b, 0x77e153ca,
			0xbabb5d54, 0xa3a06c15, 0x888d3fd6, 0x91960e97, 0xded79850, 0xc7cca911, 0xece1fad2, 0xf5facb93,
			0x7262d75c, 0x6b79e61d, 0x4054b5de, 0x594f849f, 0x160e1258, 0x0f152319, 0x243870da, 0x3d23419b,
			0x65fd6ba7, 0x7ce65ae6, 0x57cb0925, 0x4ed03864, 0x0191aea3, 0x188a9fe2, 0x33a7cc21, 0x2abcfd60,
			0xad24e1af, 0xb43fd0ee, 0x9f12832d, 0x8609b26c, 0xc94824ab, 0xd05315ea, 0xfb7e4629, 0xe2657768,
			0x2f3f79f6, 0x362448b7, 0x1d091b74, 0x04122a35, 0x4b53bcf2, 0x52488db3, 0x7965de70, 0x607eef31,
			0xe7e6f3fe, 0xfefdc2bf, 0xd5d0917c, 0xcccba03d, 0x838a36fa, 0x9a9107bb, 0xb1bc5478, 0xa8a76539,
			0x3b83984b, 0x2298a90a, 0x09b5fac9, 0x10aecb88, 0x5fef5d4f, 0x46f46c0e, 0x6dd93fcd, 0x74c20e8c,
			0xf35a1243, 0xea412302, 0xc16c70c1, 0xd8774180, 0x9736d747, 0x8e2de606, 0xa500b5c5, 0xbc1b8484,
			0x71418a1a, 0x685abb5b, 0x4377e898, 0x5a6cd9d9, 0x152d4f1e, 0x0c367e5f, 0x271b2d9c, 0x3e001cdd,
			0xb9980012, 0xa0833153, 0x8bae6290, 0x92b553d1, 0xddf4c516, 0xc4eff457, 0xefc2a794, 0xf6d996d5,
			0xae07bce9, 0xb71c8da8, 0x9c31de6b, 0x852aef2a, 0xca6b79ed, 0xd37048ac, 0xf85d1b6f, 0xe1462a2e,
			0x66de36e1, 0x7fc507a0, 0x54e85463, 0x4df36522, 0x02b2f3e5, 0x1ba9c2a4, 0x30849167, 0x299fa026,
			0xe4c5aeb8, 0xfdde9ff9, 0xd6f3cc3a, 0xcfe8fd7b, 0x80a96bbc, 0x99b25afd, 0xb29f093e, 0xab84387f,
			0x2c1c24b0, 0x350715f1, 0x1e2a4632, 0x07317773, 0x4870e1b4, 0x516bd0f5, 0x7a468336, 0x635db277,
			0xcbfad74e, 0xd2e1e60f, 0xf9ccb5cc, 0xe0d7848d, 0xaf96124a, 0xb68d230b, 0x9da070c8, 0x84bb4189,
			0x03235d46, 0x1a386c07, 0x31153fc4, 0x280e0e85, 0x674f9842, 0x7e54a903, 0x5579fac0, 0x4c62cb81,
			0x8138c51f, 0x9823f45e, 0xb30ea79d, 0xaa1596dc, 0xe554001b, 0xfc4f315a, 0xd7626299, 0xce7953d8,
			0x49e14f17, 0x50fa7e56, 0x7bd72d95, 0x62cc1cd4, 0x2d8d8a13, 0x3496bb52, 0x1fbbe891, 0x06a0d9d0,
			0x5e7ef3ec, 0x4765c2ad, 0x6c48916e, 0x7553a02f, 0x3a1236e8, 0x230907a9, 0x0824546a, 0x113f652b,
			0x96a779e4, 0x8fbc48a5, 0xa4911b66, 0xbd8a2a27, 0xf2cbbce0, 0xebd08da1, 0xc0fdde62, 0xd9e6ef23,
			0x14bce1bd, 0x0da7d0fc, 0x268a833f, 0x3f91b27e, 0x70d024b9, 0x69cb15f8, 0x42e6463b, 0x5bfd777a,
			0xdc656bb5, 0xc57e5af4, 0xee530937, 0xf7483876, 0xb809aeb1, 0xa1129ff0, 0x8a3fcc33, 0x9324fd72,
		},
		{
			0x00000000, 0x01c26a37, 0x0384d46e, 0x0246be59, 0x0709a8dc, 0x06cbc2eb, 0x048d7cb2, 0x054f1685,
			0x0e1351b8, 0x0fd13b8f, 0x0d9785d6, 0x0c55efe1, 0x091af964, 0x08d89353, 0x0a9e2d0a, 0x0b5c473d,
			0x1c26a370, 0x1de4c947, 0x1fa2771e, 0x1e601d29, 0x1b2f0bac, 0x1aed619b, 0x18abdfc2, 0x1969b5f5,
			0x1235f2c8, 0x13f798ff, 0x11b126a6, 0x10734c91, 0x153c5a14, 0x14fe3023, 0x16b88e7a, 0x177ae44d,
			0x384d46e0, 0x398f2cd7, 0x3bc9928e, 0x3a0bf8b9, 0x3f44ee3c, 0x3e86840b, 0x3cc03a52, 0x3d025065,
			0x365e1758, 0x379c7d6f, 0x35dac336, 0x3418a901, 0x3157bf84, 0x3095d5b3, 0x32d36bea, 0x331101dd,
			0x246be590, 0x25a98fa7, 0x27ef31fe, 0x262d5bc9, 0x23624d4c, 0x22a0277b, 0x20e69922, 0x2124f315,
			0x2a78b428, 0x2bbade1f, 0x29fc6046, 0x283e0a71, 0x2d711cf4, 0x2cb376c3, 0x2ef5c89a, 0x2f37a2ad,
			0x709a8dc0, 0x7158e7f7, 0x731e59ae, 0x72dc3399, 0x7793251c, 0x76514f2b, 0x7417f172, 0x75d59b45,
			0x7e89dc78, 0x7f4bb64f, 0x7d0d0816, 0x7ccf6221, 0x798074a4, 0x78421e93, 0x7a04a0ca, 0x7bc6cafd,
			0x6cbc2eb0, 0x6d7e4487, 0x6f38fade, 0x6efa90e9, 0x6bb5866c, 0x6a77ec5b, 0x68315202, 0x69f33835,
			0x62af7f08, 0x636d153f, 0x612bab66, 0x60e9c151, 0x65a6d7d4, 0x6464bde3, 0x662203ba, 0x67e0698d,
			0x48d7cb20, 0x4915a117, 0x4b531f4e, 0x4a917579, 0x4fde63fc, 0x4e1c09cb, 0x4c5ab792, 0x4d98dda5,
			0x46c49a98, 0x4706f0af, 0x45404ef6, 0x448224c1, 0x41cd3244, 0x400f5873, 0x4249e62a, 0x438b8c1d,
			0x54f16850, 0x55330267, 0x5775bc3e, 0x56b7d609, 0x53f8c08c, 0x523aaabb, 0x507c14e2, 0x51be7ed5,
			0x5ae239e8, 0x5b2053df, 0x5966ed86, 0x58a487b1, 0x5deb9134, 0x5c29fb03, 0x5e6f455a, 0x5fad2f6d,
			0xe1351b80, 0xe0f771b7, 0xe2b1cfee, 0xe373a5d9, 0xe63cb35c, 0xe7fed96b, 0xe5b86732, 0xe47a0d05,
			0xef264a38, 0xeee4200f, 0xeca29e56, 0xed60f461, 0xe82fe2e4, 0xe9ed88d3, 0xebab368a, 0xea695cbd,
			0xfd13b8f0, 0xfcd1d2c7, 0xfe976c9e, 0xff5506a9, 0xfa1a102c, 0xfbd87a1b, 0xf99ec442, 0xf85cae75,
			0xf300e948, 0xf2c2837f, 0xf0843d26, 0xf1465711, 0xf4094194, 0xf5cb2ba3, 0xf78d95fa, 0xf64fffcd,
			0xd9785d60, 0xd8ba3757, 0xdafc890e, 0xdb3ee339, 0xde71f5bc, 0xdfb39f8b, 0xddf521d2, 0xdc374be5,
			0xd76b0cd8, 0xd6a966ef, 0xd4efd8b6, 0xd52db281, 0xd062a404, 0xd1a0ce33, 0xd3e6706a, 0xd2241a5d,
			0xc55efe10, 0xc49c9427, 0xc6da2a7e, 0xc7184049, 0xc25756cc, 0xc3953cfb, 0xc1d382a2, 0xc011e895,
			0xcb4dafa8, 0xca8fc59f, 0xc8c97bc6, 0xc90b11f1, 0xcc440774, 0xcd866d43, 0xcfc0d31a, 0xce02b92d,
			0x91af9640, 0x906dfc77, 0x922b422e, 0x93e92819, 0x96a63e9c, 0x976454ab, 0x9522eaf2, 0x94e080c5,
			0x9fbcc7f8, 0x9e7eadcf, 0x9c381396, 0x9dfa79a1, 0x98b56f24, 0x99770513, 0x9b31bb4a, 0x9af3d17d,
			0x8d893530, 0x8c4b5f07, 0x8e0de15e, 0x8fcf8b69, 0x8a809dec, 0x8b42f7db, 0x89044982, 0x88c623b5,
			0x839a6488, 0x82580ebf, 0x801eb0e6, 0x81dcdad1, 0x8493cc54, 0x8551a663, 0x8717183a, 0x86d5720d,
			0xa9e2d0a0, 0xa820ba97, 0xaa6604ce, 0xaba46ef9, 0xaeeb787c, 0xaf29124b, 0xad6fac12, 0xacadc625,
			0xa7f18118, 0xa633eb2f, 0xa4755576, 0xa5b73f41, 0xa0f829c4, 0xa13a43f3, 0xa37cfdaa, 0xa2be979d,
			0xb5c473d0, 0xb40619e7, 0xb640a7be, 0xb782cd89, 0xb2cddb0c, 0xb30fb13b, 0xb1490f62, 0xb08b6555,
			0xbbd72268, 0xba15485f, 0xb853f606, 0xb9919c31, 0xbcde8ab4, 0xbd1ce083, 0xbf5a5eda, 0xbe9834ed,
		},
		{
			0x00000000, 0xb8bc6765, 0xaa09c88b, 0x12b5afee, 0x8f629757, 0x37def032, 0x256b5fdc, 0x9dd738b9,
			0xc5b428ef, 0x7d084f8a, 0x6fbde064, 0xd7018701, 0x4ad6bfb8, 0xf26ad8dd, 0xe0df7733, 0x58631056,
			0x5019579f, 0xe8a530fa, 0xfa109f14, 0x42acf871, 0xdf7bc0c8, 0x67c7a7ad, 0x75720843, 0xcdce6f26,
			0x95ad7f70, 0x2d111815, 0x3fa4b7fb, 0x8718d09e, 0x1acfe827, 0xa2738f42, 0xb0c620ac, 0x087a47c9,
			0xa032af3e, 0x188ec85b, 0x0a3b67b5, 0xb28700d0, 0x2f503869, 0x97ec5f0c, 0x8559f0e2, 0x3de59787,
			0x658687d1, 0xdd3ae0b4, 0xcf8f4f5a, 0x7733283f, 0xeae41086, 0x525877e3, 0x40edd80d, 0xf851bf68,
			0xf02bf8a1, 0x48979fc4, 0x5a22302a, 0xe29e574f, 0x7f496ff6, 0xc7f50893, 0xd540a77d, 0x6dfcc018,
			0x359fd04e, 0x8d23b72b, 0x9f9618c5, 0x272a7fa0, 0xbafd4719, 0x0241207c, 0x10f48f92, 0xa848e8f7,
			0x9b14583d, 0x23a83f58, 0x311d90b6, 0x89a1f7d3, 0x1476cf6a, 0xaccaa80f, 0xbe7f07e1, 0x06c36084,
			0x5ea070d2, 0xe61c17b7, 0xf4a9b859, 0x4c15df3c, 0xd1c2e785, 0x697e80e0, 0x7bcb2f0e, 0xc377486b,
			0xcb0d0fa2, 0x73b168c7, 0x6104c729, 0xd9b8a04c, 0x446f98f5, 0xfcd3ff90, 0xee66507e, 0x56da371b,
			0x0eb9274d, 0xb6054028, 0xa4b0efc6, 0x1c0c88a3, 0x81dbb01a, 0x3967d77f, 0x2bd27891, 0x936e1ff4,
			0x3b26f703, 0x839a9066, 0x912f3f88, 0x299358ed, 0xb4446054, 0x0cf80731, 0x1e4da8df, 0xa6f1cfba,
			0xfe92dfec, 0x462eb889, 0x549b1767, 0xec277002, 0x71f048bb, 0xc94c2fde, 0xdbf98030, 0x6345e755,
			0x6b3fa09c, 0xd383c7f9, 0xc1366817, 0x798a0f72, 0xe45d37cb, 0x5ce150ae, 0x4e54ff40, 0xf6e89825,
			0xae8b8873, 0x1637ef16, 0x048240f8, 0xbc3e279d, 0x21e91f24, 0x99557841, 0x8be0d7af, 0x335cb0ca,
			0xed59b63b, 0x55e5d15e, 0x47507eb0, 0xffec19d5, 0x623b216c, 0xda874609, 0xc832e9e7, 0x708e8e82,
			0x28ed9ed4, 0x9051f9b1, 0x82e4565f, 0x3a58313a, 0xa78f0983, 0x1f336ee6, 0x0d86c108, 0xb53aa66d,
			0xbd40e1a4, 0x05fc86c1, 0x1749292f, 0xaff54e4a, 0x322276f3, 0x8a9e1196, 0x982bbe78, 0x2097d91d,
			0x78f4c94b, 0xc048ae2e, 0xd2fd01c0, 0x6a4166a5, 0xf7965e1c, 0x4f2a3979, 0x5d9f9697, 0xe523f1f2,
			0x4d6b1905, 0xf5d77e60, 0xe762d18e, 0x5fdeb6eb, 0xc2098e52, 0x7ab5e937, 0x680046d9, 0xd0bc21bc,
			0x88df31ea, 0x3063568f, 0x22d6f961, 0x9a6a9e04, 0x07bda6bd, 0xbf01c1d8, 0xadb46e36, 0x15080953,
			0x1d724e9a, 0xa5ce29ff, 0xb77b8611, 0x0fc7e174, 0x9210d9cd, 0x2aacbea8, 0x38191146, 0x80a57623,
			0xd8c66675, 0x607a0110, 0x72cfaefe, 0xca73c99b, 0x57a4f122, 0xef189647, 0xfdad39a9, 0x45115ecc,
			0x764dee06, 0xcef18963, 0xdc44268d, 0x64f841e8, 0xf92f7951, 0x41931e34, 0x5326b1da, 0xeb9ad6bf,
			0xb3f9c6e9, 0x0b45a18c, 0x19f00e62, 0xa14c6907, 0x3c9b51be, 0x842736db, 0x96929935, 0x2e2efe50,
			0x2654b999, 0x9ee8defc, 0x8c5d7112, 0x34e11677, 0xa9362ece, 0x118a49ab, 0x033fe645, 0xbb838120,
			0xe3e09176, 0x5b5cf613, 0x49e959fd, 0xf1553e98, 0x6c820621, 0xd43e6144, 0xc68bceaa, 0x7e37a9cf,
			0xd67f4138, 0x6ec3265d, 0x7c7689b3, 0xc4caeed6, 0x591dd66f, 0xe1a1b10a, 0xf3141ee4, 0x4ba87981,
			0x13cb69d7, 0xab770eb2, 0xb9c2a15c, 0x017ec639, 0x9ca9fe80, 0x241599e5, 0x36a0360b, 0x8e1c516e,
			0x866616a7, 0x3eda71c2, 0x2c6fde2c, 0x94d3b949, 0x090481f0, 0xb1b8e695, 0xa30d497b, 0x1bb12e1e,
			0x43d23e48, 0xfb6e592d, 0xe9dbf6c3, 0x516791a6, 0xccb0a91f, 0x740cce7a, 0x66b96194, 0xde0506f1,
		},
		{
			0x00000000, 0x3d6029b0, 0x7ac05360, 0x47a07ad0, 0xf580a6c0, 0xc8e08f70, 0x8f40f5a0, 0xb220dc10,
			0x30704bc1, 0x0d106271, 0x4ab018a1, 0x77d03111, 0xc5f0ed01, 0xf890c4b1, 0xbf30be61, 0x825097d1,
			0x60e09782, 0x5d80be32, 0x1a20c4e2, 0x2740ed52, 0x95603142, 0xa80018f2, 0xefa06222, 0xd2c04b92,
			0x5090dc43, 0x6df0f5f3, 0x2a508f23, 0x1730a693, 0xa5107a83, 0x98705333, 0xdfd029e3, 0xe2b00053,
			0xc1c12f04, 0xfca106b4, 0xbb017c64, 0x866155d4, 0x344189c4, 0x0921a074, 0x4e81daa4, 0x73e1f314,
			0xf1b164c5, 0xccd14d75, 0x8b7137a5, 0xb6111e15, 0x0431c205, 0x3951ebb5, 0x7ef19165, 0x4391b8d5,
			0xa121b886, 0x9c419136, 0xdbe1ebe6, 0xe681c256, 0x54a11e46, 0x69c137f6, 0x2e614d26, 0x13016496,
			0x9151f347, 0xac31daf7, 0xeb91a027, 0xd6f18997, 0x64d15587, 0x59b17c37, 0x1e1106e7, 0x23712f57,
			0x58f35849, 0x659371f9, 0x22330b29, 0x1f532299, 0xad73fe89, 0x9013d739, 0xd7b3ade9, 0xead38459,
			0x68831388, 0x55e33a38, 0x124340e8, 0x2f236958, 0x9d03b548, 0xa0639cf8, 0xe7c3e628, 0xdaa3cf98,
			0x3813cfcb, 0x0573e67b, 0x42d39cab, 0x7fb3b51b, 0xcd93690b, 0xf0f340bb, 0xb7533a6b, 0x8a3313db,
			0x0863840a, 0x3503adba, 0x72a3d76a, 0x4fc3feda, 0xfde322ca, 0xc0830b7a, 0x872371aa, 0xba43581a,
			0x9932774d, 0xa4525efd, 0xe3f2242d, 0xde920d9d, 0x6cb2d18d, 0x51d2f83d, 0x167282ed, 0x2b12ab5d,
			0xa9423c8c, 0x9422153c, 0xd3826fec, 0xeee2465c, 0x5cc29a4c, 0x61a2b3fc, 0x2602c92c, 0x1b62e09c,
			0xf9d2e0cf, 0xc4b2c97f, 0x8312b3af, 0xbe729a1f, 0x0c52460f, 0x31326fbf, 0x7692156f, 0x4bf23cdf,
			0xc9a2ab0e, 0xf4c282be, 0xb362f86e, 0x8e02d1de, 0x3c220dce, 0x0142247e, 0x46e25eae, 0x7b82771e,
			0xb1e6b092, 0x8c869922, 0xcb26e3f2, 0xf646ca42, 0x44661652, 0x79063fe2, 0x3ea64532, 0x03c66c82,
			0x8196fb53, 0xbcf6d2e3, 0xfb56a833, 0xc6368183, 0x74165d93, 0x49767423, 0x0ed60ef3, 0x33b62743,
			0xd1062710, 0xec660ea0, 0xabc67470, 0x96a65dc0, 0x248681d0, 0x19e6a860, 0x5e46d2b0, 0x6326fb00,
			0xe1766cd1, 0xdc164561, 0x9bb63fb1, 0xa6d61601, 0x14f6ca11, 0x2996e3a1, 0x6e369971, 0x5356b0c1,
			0x70279f96, 0x4d47b626, 0x0ae7ccf6, 0x3787e546, 0x85a73956, 0xb8c710e6, 0xff676a36, 0xc2074386,
			0x4057d457, 0x7d37fde7, 0x3a978737, 0x07f7ae87, 0xb5d77297, 0x88b75b27, 0xcf1721f7, 0xf2770847,
			0x10c70814, 0x2da721a4, 0x6a075b74, 0x576772c4, 0xe547aed4, 0xd8278764, 0x9f87fdb4, 0xa2e7d404,
			0x20b743d5, 0x1dd76a65, 0x5a7710b5, 0x67173905, 0xd537e515, 0xe857cca5, 0xaff7b675, 0x92979fc5,
			0xe915e8db, 0xd475c16b, 0x93d5bbbb, 0xaeb5920b, 0x1c954e1b, 0x21f567ab, 0x66551d7b, 0x5b3534cb,
			0xd965a31a, 0xe4058aaa, 0xa3a5f07a, 0x9ec5d9ca, 0x2ce505da, 0x11852c6a, 0x562556ba, 0x6b457f0a,
			0x89f57f59, 0xb49556e9, 0xf3352c39, 0xce550589, 0x7c75d999, 0x4115f029, 0x06b58af9, 0x3bd5a349,
			0xb9853498, 0x84e51d28, 0xc34567f8, 0xfe254e48, 0x4c059258, 0x7165bbe8, 0x36c5c138, 0x0ba5e888,
			0x28d4c7df, 0x15b4ee6f, 0x521494bf, 0x6f74bd0f, 0xdd54611f, 0xe03448af, 0xa794327f, 0x9af41bcf,
			0x18a48c1e, 0x25c4a5ae, 0x6264df7e, 0x5f04f6ce, 0xed242ade, 0xd044036e, 0x97e479be, 0xaa84500e,
			0x4834505d, 0x755479ed, 0x32f4033d, 0x0f942a8d, 0xbdb4f69d, 0x80d4df2d, 0xc774a5fd, 0xfa148c4d,
			0x78441b9c, 0x4524322c, 0x028448fc, 0x3fe4614c, 0x8dc4bd5c, 0xb0a494ec, 0xf704ee3c, 0xca64c78c,
		},
		{
			0x00000000, 0xcb5cd3a5, 0x4dc8a10b, 0x869472ae, 0x9b914216, 0x50cd91b3, 0xd659e31d, 0x1d0530b8,
			0xec53826d, 0x270f51c8, 0xa19b2366, 0x6ac7f0c3, 0x77c2c07b, 0xbc9e13de, 0x3a0a6170, 0xf156b2d5,
			0x03d6029b, 0xc88ad13e, 0x4e1ea390, 0x85427035, 0x9847408d, 0x531b9328, 0xd58fe186, 0x1ed33223,
			0xef8580f6, 0x24d95353, 0xa24d21fd, 0x6911f258, 0x7414c2e0, 0xbf481145, 0x39dc63eb, 0xf280b04e,
			0x07ac0536, 0xccf0d693, 0x4a64a43d, 0x81387798, 0x9c3d4720, 0x57619485, 0xd1f5e62b, 0x1aa9358e,
			0xebff875b, 0x20a354fe, 0xa6372650, 0x6d6bf5f5, 0x706ec54d, 0xbb3216e8, 0x3da66446, 0xf6fab7e3,
			0x047a07ad, 0xcf26d408, 0x49b2a6a6, 0x82ee7503, 0x9feb45bb, 0x54b7961e, 0xd223e4b0, 0x197f3715,
			0xe82985c0, 0x23755665, 0xa5e124cb, 0x6ebdf76e, 0x73b8c7d6, 0xb8e41473, 0x3e7066dd, 0xf52cb578,
			0x0f580a6c, 0xc404d9c9, 0x4290ab67, 0x89cc78c2, 0x94c9487a, 0x5f959bdf, 0xd901e971, 0x125d3ad4,
			0xe30b8801, 0x28575ba4, 0xaec3290a, 0x659ffaaf, 0x789aca17, 0xb3c619b2, 0x35526b1c, 0xfe0eb8b9,
			0x0c8e08f7, 0xc7d2db52, 0x4146a9fc, 0x8a1a7a59, 0x971f4ae1, 0x5c439944, 0xdad7ebea, 0x118b384f,
			0xe0dd8a9a, 0x2b81593f, 0xad152b91, 0x6649f834, 0x7b4cc88c, 0xb0101b29, 0x36846987, 0xfdd8ba22,
			0x08f40f5a, 0xc3a8dcff, 0x453cae51, 0x8e607df4, 0x93654d4c, 0x58399ee9, 0xdeadec47, 0x15f13fe2,
			0xe4a78d37, 0x2ffb5e92, 0xa96f2c3c, 0x6233ff99, 0x7f36cf21, 0xb46a1c84, 0x32fe6e2a, 0xf9a2bd8f,
			0x0b220dc1, 0xc07ede64, 0x46eaacca, 0x8db67f6f, 0x90b34fd7, 0x5bef9c72, 0xdd7beedc, 0x16273d79,
			0xe7718fac, 0x2c2d5c09, 0xaab92ea7, 0x61e5fd02, 0x7ce0cdba, 0xb7bc1e1f, 0x31286cb1, 0xfa74bf14,
			0x1eb014d8, 0xd5ecc77d, 0x5378b5d3, 0x98246676, 0x852156ce, 0x4e7d856b, 0xc8e9f7c5, 0x03b52460,
			0xf2e396b5, 0x39bf4510, 0xbf2b37be, 0x7477e41b, 0x6972d4a3, 0xa22e0706, 0x24ba75a8, 0xefe6a60d,
			0x1d661643, 0xd63ac5e6, 0x50aeb748, 0x9bf264ed, 0x86f75455, 0x4dab87f0, 0xcb3ff55e, 0x006326fb,
			0xf135942e, 0x3a69478b, 0xbcfd3525, 0x77a1e680, 0x6aa4d638, 0xa1f8059d, 0x276c7733, 0xec30a496,
			0x191c11ee, 0xd240c24b, 0x54d4b0e5, 0x9f886340, 0x828d53f8, 0x49d1805d, 0xcf45f2f3, 0x04192156,
			0xf54f9383, 0x3e134026, 0xb8873288, 0x73dbe12d, 0x6eded195, 0xa5820230, 0x2316709e, 0xe84aa33b,
			0x1aca1375, 0xd196c0d0, 0x5702b27e, 0x9c5e61db, 0x815b5163, 0x4a0782c6, 0xcc93f068, 0x07cf23cd,
			0xf6999118, 0x3dc542bd, 0xbb513013, 0x700de3b6, 0x6d08d30e, 0xa65400ab, 0x20c07205, 0xeb9ca1a0,
			0x11e81eb4, 0xdab4cd11, 0x5c20bfbf, 0x977c6c1a, 0x8a795ca2, 0x41258f07, 0xc7b1fda9, 0x0ced2e0c,
			0xfdbb9cd9, 0x36e74f7c, 0xb0733dd2, 0x7b2fee77, 0x662adecf, 0xad760d6a, 0x2be27fc4, 0xe0beac61,
			0x123e1c2f, 0xd962cf8a, 0x5ff6bd24, 0x94aa6e81, 0x89af5e39, 0x42f38d9c, 0xc467ff32, 0x0f3b2c97,
			0xfe6d9e42, 0x35314de7, 0xb3a53f49, 0x78f9ecec, 0x65fcdc54, 0xaea00ff1, 0x28347d5f, 0xe368aefa,
			0x16441b82, 0xdd18c827, 0x5b8cba89, 0x90d0692c, 0x8dd55994, 0x46898a31, 0xc01df89f, 0x0b412b3a,
			0xfa1799ef, 0x314b4a4a, 0xb7df38e4, 0x7c83eb41, 0x6186dbf9, 0xaada085c, 0x2c4e7af2, 0xe712a957,
			0x15921919, 0xdececabc, 0x585ab812, 0x93066bb7, 0x8e035b0f, 0x455f88aa, 0xc3cbfa04, 0x089729a1,
			0xf9c19b74, 0x329d48d1, 0xb4093a7f, 0x7f55e9da, 0x6250d962, 0xa90c0ac7, 0x2f987869, 0xe4c4abcc,
		},
		{
			0x00000000, 0xa6770bb4, 0x979f1129, 0x31e81a9d, 0xf44f2413, 0x52382fa7, 0x63d0353a, 0xc5a73e8e,
			0x33ef4e67, 0x959845d3, 0xa4705f4e, 0x020754fa, 0xc7a06a74, 0x61d761c0, 0x503f7b5d, 0xf64870e9,
			0x67de9cce, 0xc1a9977a, 0xf0418de7, 0x56368653, 0x9391b8dd, 0x35e6b369, 0x040ea9f4, 0xa279a240,
			0x5431d2a9, 0xf246d91d, 0xc3aec380, 0x65d9c834, 0xa07ef6ba, 0x0609fd0e, 0x37e1e793, 0x9196ec27,
			0xcfbd399c, 0x69ca3228, 0x582228b5, 0xfe552301, 0x3bf21d8f, 0x9d85163b, 0xac6d0ca6, 0x0a1a0712,
			0xfc5277fb, 0x5a257c4f, 0x6bcd66d2, 0xcdba6d66, 0x081d53e8, 0xae6a585c, 0x9f8242c1, 0x39f54975,
			0xa863a552, 0x0e14aee6, 0x3ffcb47b, 0x998bbfcf, 0x5c2c8141, 0xfa5b8af5, 0xcbb39068, 0x6dc49bdc,
			0x9b8ceb35, 0x3dfbe081, 0x0c13fa1c, 0xaa64f1a8, 0x6fc3cf26, 0xc9b4c492, 0xf85cde0f, 0x5e2bd5bb,
			0x440b7579, 0xe27c7ecd, 0xd3946450, 0x75e36fe4, 0xb044516a, 0x16335ade, 0x27db4043, 0x81ac4bf7,
			0x77e43b1e, 0xd19330aa, 0xe07b2a37, 0x460c2183, 0x83ab1f0d, 0x25dc14b9, 0x14340e24, 0xb2430590,
			0x23d5e9b7, 0x85a2e203, 0xb44af89e, 0x123df32a, 0xd79acda4, 0x71edc610, 0x4005dc8d, 0xe672d739,
			0x103aa7d0, 0xb64dac64, 0x87a5b6f9, 0x21d2bd4d, 0xe47583c3, 0x42028877, 0x73ea92ea, 0xd59d995e,
			0x8bb64ce5, 0x2dc14751, 0x1c295dcc, 0xba5e5678, 0x7ff968f6, 0xd98e6342, 0xe86679df, 0x4e11726b,
			0xb8590282, 0x1e2e0936, 0x2fc613ab, 0x89b1181f, 0x4c162691, 0xea612d25, 0xdb8937b8, 0x7dfe3c0c,
			0xec68d02b, 0x4a1fdb9f, 0x7bf7c102, 0xdd80cab6, 0x1827f438, 0xbe50ff8c, 0x8fb8e511, 0x29cfeea5,
			0xdf879e4c, 0x79f095f8, 0x48188f65, 0xee6f84d1, 0x2bc8ba5f, 0x8dbfb1eb, 0xbc57ab76, 0x1a20a0c2,
			0x8816eaf2, 0x2e61e146, 0x1f89fbdb, 0xb9fef06f, 0x7c59cee1, 0xda2ec555, 0xebc6dfc8, 0x4db1d47c,
			0xbbf9a495, 0x1d8eaf21, 0x2c66b5bc, 0x8a11be08, 0x4fb68086, 0xe9c18b32, 0xd82991af, 0x7e5e9a1b,
			0xefc8763c, 0x49bf7d88, 0x78576715, 0xde206ca1, 0x1b87522f, 0xbdf0599b, 0x8c184306, 0x2a6f48b2,
			0xdc27385b, 0x7a5033ef, 0x4bb82972, 0xedcf22c6, 0x28681c48, 0x8e1f17fc, 0xbff70d61, 0x198006d5,
			0x47abd36e, 0xe1dcd8da, 0xd034c247, 0x7643c9f3, 0xb3e4f77d, 0x1593fcc9, 0x247be654, 0x820cede0,
			0x74449d09, 0xd23396bd, 0xe3db8c20, 0x45ac8794, 0x800bb91a, 0x267cb2ae, 0x1794a833, 0xb1e3a387,
			0x20754fa0, 0x86024414, 0xb7ea5e89, 0x119d553d, 0xd43a6bb3, 0x724d6007, 0x43a57a9a, 0xe5d2712e,
			0x139a01c7, 0xb5ed0a73, 0x840510ee, 0x22721b5a, 0xe7d525d4, 0x41a22e60, 0x704a34fd, 0xd63d3f49,
			0xcc1d9f8b, 0x6a6a943f, 0x5b828ea2, 0xfdf58516, 0x3852bb98, 0x9e25b02c, 0xafcdaab1, 0x09baa105,
			0xfff2d1ec, 0x5985da58, 0x686dc0c5, 0xce1acb71, 0x0bbdf5ff, 0xadcafe4b, 0x9c22e4d6, 0x3a55ef62,
			0xabc30345, 0x0db408f1, 0x3c5c126c, 0x9a2b19d8, 0x5f8c2756, 0xf9fb2ce2, 0xc813367f, 0x6e643dcb,
			0x982c4d22, 0x3e5b4696, 0x0fb35c0b, 0xa9c457bf, 0x6c636931, 0xca146285, 0xfbfc7818, 0x5d8b73ac,
			0x03a0a617, 0xa5d7ada3, 0x943fb73e, 0x3248bc8a, 0xf7ef8204, 0x519889b0, 0x6070932d, 0xc6079899,
			0x304fe870, 0x9638e3c4, 0xa7d0f959, 0x01a7f2ed, 0xc400cc63, 0x6277c7d7, 0x539fdd4a, 0xf5e8d6fe,
			0x647e3ad9, 0xc209316d, 0xf3e12bf0, 0x55962044, 0x90311eca, 0x3646157e, 0x07ae0fe3, 0xa1d90457,
			0x579174be, 0xf1e67f0a, 0xc00e6597, 0x66796e23, 0xa3de50ad, 0x05a95b19, 0x34414184, 0x92364a30,
		},
		{
			0x00000000, 0xccaa009e, 0x4225077d, 0x8e8f07e3, 0x844a0efa, 0x48e00e64, 0xc66f0987, 0x0ac50919,
			0xd3e51bb5, 0x1f4f1b2b, 0x91c01cc8, 0x5d6a1c56, 0x57af154f, 0x9b0515d1, 0x158a1232, 0xd92012ac,
			0x7cbb312b, 0xb01131b5, 0x3e9e3656, 0xf23436c8, 0xf8f13fd1, 0x345b3f4f, 0xbad438ac, 0x767e3832,
			0xaf5e2a9e, 0x63f42a00, 0xed7b2de3, 0x21d12d7d, 0x2b142464, 0xe7be24fa, 0x69312319, 0xa59b2387,
			0xf9766256, 0x35dc62c8, 0xbb53652b, 0x77f965b5, 0x7d3c6cac, 0xb1966c32, 0x3f196bd1, 0xf3b36b4f,
			0x2a9379e3, 0xe639797d, 0x68b67e9e, 0xa41c7e00, 0xaed97719, 0x62737787, 0xecfc7064, 0x205670fa,
			0x85cd537d, 0x496753e3, 0xc7e85400, 0x0b42549e, 0x01875d87, 0xcd2d5d19, 0x43a25afa, 0x8f085a64,
			0x562848c8, 0x9a824856, 0x140d4fb5, 0xd8a74f2b, 0xd2624632, 0x1ec846ac, 0x9047414f, 0x5ced41d1,
			0x299dc2ed, 0xe537c273, 0x6bb8c590, 0xa712c50e, 0xadd7cc17, 0x617dcc89, 0xeff2cb6a, 0x2358cbf4,
			0xfa78d958, 0x36d2d9c6, 0xb85dde25, 0x74f7debb, 0x7e32d7a2, 0xb298d73c, 0x3c17d0df, 0xf0bdd041,
			0x5526f3c6, 0x998cf358, 0x1703f4bb, 0xdba9f425, 0xd16cfd3c, 0x1dc6fda2, 0x9349fa41, 0x5fe3fadf,
			0x86c3e873, 0x4a69e8ed, 0xc4e6ef0e, 0x084cef90, 0x0289e689, 0xce23e617, 0x40ace1f4, 0x8c06e16a,
			0xd0eba0bb, 0x1c41a025, 0x92cea7c6, 0x5e64a758, 0x54a1ae41, 0x980baedf, 0x1684a93c, 0xda2ea9a2,
			0x030ebb0e, 0xcfa4bb90, 0x412bbc73, 0x8d81bced, 0x8744b5f4, 0x4beeb56a, 0xc561b289, 0x09cbb217,
			0xac509190, 0x60fa910e, 0xee7596ed, 0x22df9673, 0x281a9f6a, 0xe4b09ff4, 0x6a3f9817, 0xa6959889,
			0x7fb58a25, 0xb31f8abb, 0x3d908d58, 0xf13a8dc6, 0xfbff84df, 0x37558441, 0xb9da83a2, 0x7570833c,
			0x533b85da, 0x9f918544, 0x111e82a7, 0xddb48239, 0xd7718b20, 0x1bdb8bbe, 0x95548c5d, 0x59fe8cc3,
			0x80de9e6f, 0x4c749ef1, 0xc2fb9912, 0x0e51998c, 0x04949095, 0xc83e900b, 0x46b197e8, 0x8a1b9776,
			0x2f80b4f1, 0xe32ab46f, 0x6da5b38c, 0xa10fb312, 0xabcaba0b, 0x6760ba95, 0xe9efbd76, 0x2545bde8,
			0xfc65af44, 0x30cfafda, 0xbe40a839, 0x72eaa8a7, 0x782fa1be, 0xb485a120, 0x3a0aa6c3, 0xf6a0a65d,
			0xaa4de78c, 0x66e7e712, 0xe868e0f1, 0x24c2e06f, 0x2e07e976, 0xe2ade9e8, 0x6c22ee0b, 0xa088ee95,
			0x79a8fc39, 0xb502fca7, 0x3b8dfb44, 0xf727fbda, 0xfde2f2c3, 0x3148f25d, 0xbfc7f5be, 0x736df520,
			0xd6f6d6a7, 0x1a5cd639, 0x94d3d1da, 0x5879d144, 0x52bcd85d, 0x9e16d8c3, 0x1099df20, 0xdc33dfbe,
			0x0513cd12, 0xc9b9cd8c, 0x4736ca6f, 0x8b9ccaf1, 0x8159c3e8, 0x4df3c376, 0xc37cc495, 0x0fd6c40b,
			0x7aa64737, 0xb60c47a9, 0x3883404a, 0xf42940d4, 0xfeec49cd, 0x32464953, 0xbcc94eb0, 0x70634e2e,
			0xa9435c82, 0x65e95c1c, 0xeb665bff, 0x27cc5b61, 0x2d095278, 0xe1a352e6, 0x6f2c5505, 0xa386559b,
			0x061d761c, 0xcab77682, 0x44387161, 0x889271ff, 0x825778e6, 0x4efd7878, 0xc0727f9b, 0x0cd87f05,
			0xd5f86da9, 0x19526d37, 0x97dd6ad4, 0x5b776a4a, 0x51b26353, 0x9d1863cd, 0x1397642e, 0xdf3d64b0,
			0x83d02561, 0x4f7a25ff, 0xc1f5221c, 0x0d5f2282, 0x079a2b9b, 0xcb302b05, 0x45bf2ce6, 0x89152c78,
			0x50353ed4, 0x9c9f3e4a, 0x121039a9, 0xdeba3937, 0xd47f302e, 0x18d530b0, 0x965a3753, 0x5af037cd,
			0xff6b144a, 0x33c114d4, 0xbd4e1337, 0x71e413a9, 0x7b211ab0, 0xb78b1a2e, 0x39041dcd, 0xf5ae1d53,
			0x2c8e0fff, 0xe0240f61, 0x6eab0882, 0xa201081c, 0xa8c40105, 0x646e019b, 0xeae10678, 0x264b06e6,
		},
	};
	const unsigned char *p = (const unsigned char *)d;

	crc = ~crc;
	while (n >= 8) {
		uint32_t lo = crc ^ ((uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24);
		uint32_t hi = (uint32_t)p[4] | (uint32_t)p[5] << 8 | (uint32_t)p[6] << 16 | (uint32_t)p[7] << 24;

		crc = t[7][lo & 0xff] ^ t[6][(lo >> 8) & 0xff] ^ t[5][(lo >> 16) & 0xff] ^ t[4][lo >> 24] ^
		      t[3][hi & 0xff] ^ t[2][(hi >> 8) & 0xff] ^ t[1][(hi >> 16) & 0xff] ^ t[0][hi >> 24];
		p += 8;
		n -= 8;
	}
	while (n--)
#if defined(MK_MUTATE) && MK_MUTATE == 4073
		crc = t[0][(crc ^ *p++) & 0xff] ^ (crc >> 7);
#else
		crc = t[0][(crc ^ *p++) & 0xff] ^ (crc >> 8);
#endif
	return ~crc;
}

/*
 * The decoder. The output goes straight into the caller's out, which doubles as the LZ77 window: a distance is
 * checked against what this stream has produced, so no second copy of the output is kept. A Huffman code is decoded
 * through a table indexed by the next few input bits. Codes longer than the table's index fall back to a search over
 * the canonical code (RFC 1951 section 3.2.2), which is short and rare, since a long code stands for a rare symbol.
 *
 * Code sets: an over-subscribed set is refused. An incomplete set is refused except for the one RFC 1951 section
 * 3.2.7 describes, a single code of length one; that form is accepted in every alphabet, and a distance code may
 * also be empty when the block holds only literals. A literal/length set must give end-of-block a code. A dynamic
 * header listing more than 286 literal/length codes or more than 30 distance codes is refused, since symbols
 * 286, 287, 30 and 31 never occur in valid data. Length symbol 284 with all five extra bits set gives 258, by the
 * table's arithmetic.
 *
 * The fixed codes of RFC 1951 section 3.2.6 are constant tables, the ones mk_zi_build_ makes from the fixed code
 * lengths (test/gen_zlib.c writes them). Dynamic codes live in the call's own state.
 */
enum {
	MK_ZI_MAXLEN = 15,	/* longest code RFC 1951 allows */
	MK_ZI_LBITS = 10,	/* index bits of the literal/length table */
	MK_ZI_DBITS = 8,	/* index bits of the distance table */
	MK_ZI_CBITS = 7,	/* index bits of the code-length table; its codes are at most 7 bits, so none are long */
	MK_ZI_FAST_ROOM = 258 + 16,	/* most the fast loop writes for one symbol: a longest match and a copy's overshoot */
};

/*
 * A table entry. Bits 0-5: the code's length, alone in the low six bits so that a 64-bit shift can take the entry
 * itself as its count. Bits 8-11: how many extra bits follow the code. Bits 12-14: the kind. Bits 16-31: the value,
 * which is a literal byte or code-length symbol, a length or distance base, or, for a long code, the first index
 * bits of the code read most significant bit first.
 */
enum { MK_ZI_K_LIT, MK_ZI_K_BASE, MK_ZI_K_EOB, MK_ZI_K_LONG, MK_ZI_K_BAD };
#define MK_ZI_ENT(kind, extra, value) ((uint32_t)(value) << 16 | (uint32_t)(kind) << 12 | (uint32_t)(extra) << 8)
#define MK_ZI_E_LEN(e) ((e) & 63)
#define MK_ZI_E_EXTRA(e) ((e) >> 8 & 15)
#define MK_ZI_E_KIND(e) ((e) >> 12 & 7)
#define MK_ZI_E_VAL(e) ((e) >> 16)

/* RFC 1951 section 3.2.5: bases and extra bits of length symbols 257-285 and distance symbols 0-29. */
static const uint16_t mk_zi_len_base_[29] = { 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67,
				       83, 99, 115, 131, 163, 195, 227, 258 };
static const unsigned char mk_zi_len_extra_[29] = { 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4,
					     5, 5, 5, 5, 0 };
static const uint16_t mk_zi_dist_base_[30] = { 1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769,
					1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577 };
static const unsigned char mk_zi_dist_extra_[30] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10,
					      11, 11, 12, 12, 13, 13 };
/* RFC 1951 section 3.2.7: the order in which code-length code lengths are sent. */
static const unsigned char mk_zi_cl_order_[19] = { 16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15 };

/*
 * A canonical Huffman code. fast has 1 << bits entries. first, count and start describe each code length: the
 * numeric value of its first code, how many codes it has, and where they begin in ent, which holds every code's
 * entry in canonical order (by length, then by symbol).
 */
struct mk_zi_code_ {
	const uint32_t *fast;
	unsigned bits;
	unsigned first[MK_ZI_MAXLEN + 1], count[MK_ZI_MAXLEN + 1], start[MK_ZI_MAXLEN + 1];
	uint32_t ent[288];
};

/*
 * One call's state. The bit buffer bb holds nb bits, next bit lowest; ghost of them are zeros past the input's end.
 * This stream's output runs from start to pos in out; lim is start plus the caller's maximum, and capmax the most
 * buffer the stream can need. room is set when out had no room for a write: a fixed out too small, or its grow
 * refused.
 */
struct mk_zi_inf_ {
	const unsigned char *in, *end;
	uint64_t bb;
	unsigned nb, ghost;
	mk_zlib_out *out;
	size_t start, pos, lim, capmax;
	int room;
	struct mk_zi_code_ lit, dist, cl;
	uint32_t lfast[1 << MK_ZI_LBITS], dfast[1 << MK_ZI_DBITS], cfast[1 << MK_ZI_CBITS];
};

static inline const struct mk_zi_code_ *mk_zi_fixed_lit_(void)
{
	static const uint32_t fast[1 << MK_ZI_LBITS] = {
		0x00002007, 0x00500008, 0x00100008, 0x00731408, 0x001f1207, 0x00700008, 0x00300008, 0x00c00009,
		0x000a1007, 0x00600008, 0x00200008, 0x00a00009, 0x00000008, 0x00800008, 0x00400008, 0x00e00009,
		0x00061007, 0x00580008, 0x00180008, 0x00900009, 0x003b1307, 0x00780008, 0x00380008, 0x00d00009,
		0x00111107, 0x00680008, 0x00280008, 0x00b00009, 0x00080008, 0x00880008, 0x00480008, 0x00f00009,
		0x00041007, 0x00540008, 0x00140008, 0x00e31508, 0x002b1307, 0x00740008, 0x00340008, 0x00c80009,
		0x000d1107, 0x00640008, 0x00240008, 0x00a80009, 0x00040008, 0x00840008, 0x00440008, 0x00e80009,
		0x00081007, 0x005c0008, 0x001c0008, 0x00980009, 0x00531407, 0x007c0008, 0x003c0008, 0x00d80009,
		0x00171207, 0x006c0008, 0x002c0008, 0x00b80009, 0x000c0008, 0x008c0008, 0x004c0008, 0x00f80009,
		0x00031007, 0x00520008, 0x00120008, 0x00a31508, 0x00231307, 0x00720008, 0x00320008, 0x00c40009,
		0x000b1107, 0x00620008, 0x00220008, 0x00a40009, 0x00020008, 0x00820008, 0x00420008, 0x00e40009,
		0x00071007, 0x005a0008, 0x001a0008, 0x00940009, 0x00431407, 0x007a0008, 0x003a0008, 0x00d40009,
		0x00131207, 0x006a0008, 0x002a0008, 0x00b40009, 0x000a0008, 0x008a0008, 0x004a0008, 0x00f40009,
		0x00051007, 0x00560008, 0x00160008, 0x00004008, 0x00331307, 0x00760008, 0x00360008, 0x00cc0009,
		0x000f1107, 0x00660008, 0x00260008, 0x00ac0009, 0x00060008, 0x00860008, 0x00460008, 0x00ec0009,
		0x00091007, 0x005e0008, 0x001e0008, 0x009c0009, 0x00631407, 0x007e0008, 0x003e0008, 0x00dc0009,
		0x001b1207, 0x006e0008, 0x002e0008, 0x00bc0009, 0x000e0008, 0x008e0008, 0x004e0008, 0x00fc0009,
		0x00002007, 0x00510008, 0x00110008, 0x00831508, 0x001f1207, 0x00710008, 0x00310008, 0x00c20009,
		0x000a1007, 0x00610008, 0x00210008, 0x00a20009, 0x00010008, 0x00810008, 0x00410008, 0x00e20009,
		0x00061007, 0x00590008, 0x00190008, 0x00920009, 0x003b1307, 0x00790008, 0x00390008, 0x00d20009,
		0x00111107, 0x00690008, 0x00290008, 0x00b20009, 0x00090008, 0x00890008, 0x00490008, 0x00f20009,
		0x00041007, 0x00550008, 0x00150008, 0x01021008, 0x002b1307, 0x00750008, 0x00350008, 0x00ca0009,
		0x000d1107, 0x00650008, 0x00250008, 0x00aa0009, 0x00050008, 0x00850008, 0x00450008, 0x00ea0009,
		0x00081007, 0x005d0008, 0x001d0008, 0x009a0009, 0x00531407, 0x007d0008, 0x003d0008, 0x00da0009,
		0x00171207, 0x006d0008, 0x002d0008, 0x00ba0009, 0x000d0008, 0x008d0008, 0x004d0008, 0x00fa0009,
		0x00031007, 0x00530008, 0x00130008, 0x00c31508, 0x00231307, 0x00730008, 0x00330008, 0x00c60009,
		0x000b1107, 0x00630008, 0x00230008, 0x00a60009, 0x00030008, 0x00830008, 0x00430008, 0x00e60009,
		0x00071007, 0x005b0008, 0x001b0008, 0x00960009, 0x00431407, 0x007b0008, 0x003b0008, 0x00d60009,
		0x00131207, 0x006b0008, 0x002b0008, 0x00b60009, 0x000b0008, 0x008b0008, 0x004b0008, 0x00f60009,
		0x00051007, 0x00570008, 0x00170008, 0x00004008, 0x00331307, 0x00770008, 0x00370008, 0x00ce0009,
		0x000f1107, 0x00670008, 0x00270008, 0x00ae0009, 0x00070008, 0x00870008, 0x00470008, 0x00ee0009,
		0x00091007, 0x005f0008, 0x001f0008, 0x009e0009, 0x00631407, 0x007f0008, 0x003f0008, 0x00de0009,
		0x001b1207, 0x006f0008, 0x002f0008, 0x00be0009, 0x000f0008, 0x008f0008, 0x004f0008, 0x00fe0009,
		0x00002007, 0x00500008, 0x00100008, 0x00731408, 0x001f1207, 0x00700008, 0x00300008, 0x00c10009,
		0x000a1007, 0x00600008, 0x00200008, 0x00a10009, 0x00000008, 0x00800008, 0x00400008, 0x00e10009,
		0x00061007, 0x00580008, 0x00180008, 0x00910009, 0x003b1307, 0x00780008, 0x00380008, 0x00d10009,
		0x00111107, 0x00680008, 0x00280008, 0x00b10009, 0x00080008, 0x00880008, 0x00480008, 0x00f10009,
		0x00041007, 0x00540008, 0x00140008, 0x00e31508, 0x002b1307, 0x00740008, 0x00340008, 0x00c90009,
		0x000d1107, 0x00640008, 0x00240008, 0x00a90009, 0x00040008, 0x00840008, 0x00440008, 0x00e90009,
		0x00081007, 0x005c0008, 0x001c0008, 0x00990009, 0x00531407, 0x007c0008, 0x003c0008, 0x00d90009,
		0x00171207, 0x006c0008, 0x002c0008, 0x00b90009, 0x000c0008, 0x008c0008, 0x004c0008, 0x00f90009,
		0x00031007, 0x00520008, 0x00120008, 0x00a31508, 0x00231307, 0x00720008, 0x00320008, 0x00c50009,
		0x000b1107, 0x00620008, 0x00220008, 0x00a50009, 0x00020008, 0x00820008, 0x00420008, 0x00e50009,
		0x00071007, 0x005a0008, 0x001a0008, 0x00950009, 0x00431407, 0x007a0008, 0x003a0008, 0x00d50009,
		0x00131207, 0x006a0008, 0x002a0008, 0x00b50009, 0x000a0008, 0x008a0008, 0x004a0008, 0x00f50009,
		0x00051007, 0x00560008, 0x00160008, 0x00004008, 0x00331307, 0x00760008, 0x00360008, 0x00cd0009,
		0x000f1107, 0x00660008, 0x00260008, 0x00ad0009, 0x00060008, 0x00860008, 0x00460008, 0x00ed0009,
		0x00091007, 0x005e0008, 0x001e0008, 0x009d0009, 0x00631407, 0x007e0008, 0x003e0008, 0x00dd0009,
		0x001b1207, 0x006e0008, 0x002e0008, 0x00bd0009, 0x000e0008, 0x008e0008, 0x004e0008, 0x00fd0009,
		0x00002007, 0x00510008, 0x00110008, 0x00831508, 0x001f1207, 0x00710008, 0x00310008, 0x00c30009,
		0x000a1007, 0x00610008, 0x00210008, 0x00a30009, 0x00010008, 0x00810008, 0x00410008, 0x00e30009,
		0x00061007, 0x00590008, 0x00190008, 0x00930009, 0x003b1307, 0x00790008, 0x00390008, 0x00d30009,
		0x00111107, 0x00690008, 0x00290008, 0x00b30009, 0x00090008, 0x00890008, 0x00490008, 0x00f30009,
		0x00041007, 0x00550008, 0x00150008, 0x01021008, 0x002b1307, 0x00750008, 0x00350008, 0x00cb0009,
		0x000d1107, 0x00650008, 0x00250008, 0x00ab0009, 0x00050008, 0x00850008, 0x00450008, 0x00eb0009,
		0x00081007, 0x005d0008, 0x001d0008, 0x009b0009, 0x00531407, 0x007d0008, 0x003d0008, 0x00db0009,
		0x00171207, 0x006d0008, 0x002d0008, 0x00bb0009, 0x000d0008, 0x008d0008, 0x004d0008, 0x00fb0009,
		0x00031007, 0x00530008, 0x00130008, 0x00c31508, 0x00231307, 0x00730008, 0x00330008, 0x00c70009,
		0x000b1107, 0x00630008, 0x00230008, 0x00a70009, 0x00030008, 0x00830008, 0x00430008, 0x00e70009,
		0x00071007, 0x005b0008, 0x001b0008, 0x00970009, 0x00431407, 0x007b0008, 0x003b0008, 0x00d70009,
		0x00131207, 0x006b0008, 0x002b0008, 0x00b70009, 0x000b0008, 0x008b0008, 0x004b0008, 0x00f70009,
		0x00051007, 0x00570008, 0x00170008, 0x00004008, 0x00331307, 0x00770008, 0x00370008, 0x00cf0009,
		0x000f1107, 0x00670008, 0x00270008, 0x00af0009, 0x00070008, 0x00870008, 0x00470008, 0x00ef0009,
		0x00091007, 0x005f0008, 0x001f0008, 0x009f0009, 0x00631407, 0x007f0008, 0x003f0008, 0x00df0009,
		0x001b1207, 0x006f0008, 0x002f0008, 0x00bf0009, 0x000f0008, 0x008f0008, 0x004f0008, 0x00ff0009,
		0x00002007, 0x00500008, 0x00100008, 0x00731408, 0x001f1207, 0x00700008, 0x00300008, 0x00c00009,
		0x000a1007, 0x00600008, 0x00200008, 0x00a00009, 0x00000008, 0x00800008, 0x00400008, 0x00e00009,
		0x00061007, 0x00580008, 0x00180008, 0x00900009, 0x003b1307, 0x00780008, 0x00380008, 0x00d00009,
		0x00111107, 0x00680008, 0x00280008, 0x00b00009, 0x00080008, 0x00880008, 0x00480008, 0x00f00009,
		0x00041007, 0x00540008, 0x00140008, 0x00e31508, 0x002b1307, 0x00740008, 0x00340008, 0x00c80009,
		0x000d1107, 0x00640008, 0x00240008, 0x00a80009, 0x00040008, 0x00840008, 0x00440008, 0x00e80009,
		0x00081007, 0x005c0008, 0x001c0008, 0x00980009, 0x00531407, 0x007c0008, 0x003c0008, 0x00d80009,
		0x00171207, 0x006c0008, 0x002c0008, 0x00b80009, 0x000c0008, 0x008c0008, 0x004c0008, 0x00f80009,
		0x00031007, 0x00520008, 0x00120008, 0x00a31508, 0x00231307, 0x00720008, 0x00320008, 0x00c40009,
		0x000b1107, 0x00620008, 0x00220008, 0x00a40009, 0x00020008, 0x00820008, 0x00420008, 0x00e40009,
		0x00071007, 0x005a0008, 0x001a0008, 0x00940009, 0x00431407, 0x007a0008, 0x003a0008, 0x00d40009,
		0x00131207, 0x006a0008, 0x002a0008, 0x00b40009, 0x000a0008, 0x008a0008, 0x004a0008, 0x00f40009,
		0x00051007, 0x00560008, 0x00160008, 0x00004008, 0x00331307, 0x00760008, 0x00360008, 0x00cc0009,
		0x000f1107, 0x00660008, 0x00260008, 0x00ac0009, 0x00060008, 0x00860008, 0x00460008, 0x00ec0009,
		0x00091007, 0x005e0008, 0x001e0008, 0x009c0009, 0x00631407, 0x007e0008, 0x003e0008, 0x00dc0009,
		0x001b1207, 0x006e0008, 0x002e0008, 0x00bc0009, 0x000e0008, 0x008e0008, 0x004e0008, 0x00fc0009,
		0x00002007, 0x00510008, 0x00110008, 0x00831508, 0x001f1207, 0x00710008, 0x00310008, 0x00c20009,
		0x000a1007, 0x00610008, 0x00210008, 0x00a20009, 0x00010008, 0x00810008, 0x00410008, 0x00e20009,
		0x00061007, 0x00590008, 0x00190008, 0x00920009, 0x003b1307, 0x00790008, 0x00390008, 0x00d20009,
		0x00111107, 0x00690008, 0x00290008, 0x00b20009, 0x00090008, 0x00890008, 0x00490008, 0x00f20009,
		0x00041007, 0x00550008, 0x00150008, 0x01021008, 0x002b1307, 0x00750008, 0x00350008, 0x00ca0009,
		0x000d1107, 0x00650008, 0x00250008, 0x00aa0009, 0x00050008, 0x00850008, 0x00450008, 0x00ea0009,
		0x00081007, 0x005d0008, 0x001d0008, 0x009a0009, 0x00531407, 0x007d0008, 0x003d0008, 0x00da0009,
		0x00171207, 0x006d0008, 0x002d0008, 0x00ba0009, 0x000d0008, 0x008d0008, 0x004d0008, 0x00fa0009,
		0x00031007, 0x00530008, 0x00130008, 0x00c31508, 0x00231307, 0x00730008, 0x00330008, 0x00c60009,
		0x000b1107, 0x00630008, 0x00230008, 0x00a60009, 0x00030008, 0x00830008, 0x00430008, 0x00e60009,
		0x00071007, 0x005b0008, 0x001b0008, 0x00960009, 0x00431407, 0x007b0008, 0x003b0008, 0x00d60009,
		0x00131207, 0x006b0008, 0x002b0008, 0x00b60009, 0x000b0008, 0x008b0008, 0x004b0008, 0x00f60009,
		0x00051007, 0x00570008, 0x00170008, 0x00004008, 0x00331307, 0x00770008, 0x00370008, 0x00ce0009,
		0x000f1107, 0x00670008, 0x00270008, 0x00ae0009, 0x00070008, 0x00870008, 0x00470008, 0x00ee0009,
		0x00091007, 0x005f0008, 0x001f0008, 0x009e0009, 0x00631407, 0x007f0008, 0x003f0008, 0x00de0009,
		0x001b1207, 0x006f0008, 0x002f0008, 0x00be0009, 0x000f0008, 0x008f0008, 0x004f0008, 0x00fe0009,
		0x00002007, 0x00500008, 0x00100008, 0x00731408, 0x001f1207, 0x00700008, 0x00300008, 0x00c10009,
		0x000a1007, 0x00600008, 0x00200008, 0x00a10009, 0x00000008, 0x00800008, 0x00400008, 0x00e10009,
		0x00061007, 0x00580008, 0x00180008, 0x00910009, 0x003b1307, 0x00780008, 0x00380008, 0x00d10009,
		0x00111107, 0x00680008, 0x00280008, 0x00b10009, 0x00080008, 0x00880008, 0x00480008, 0x00f10009,
		0x00041007, 0x00540008, 0x00140008, 0x00e31508, 0x002b1307, 0x00740008, 0x00340008, 0x00c90009,
		0x000d1107, 0x00640008, 0x00240008, 0x00a90009, 0x00040008, 0x00840008, 0x00440008, 0x00e90009,
		0x00081007, 0x005c0008, 0x001c0008, 0x00990009, 0x00531407, 0x007c0008, 0x003c0008, 0x00d90009,
		0x00171207, 0x006c0008, 0x002c0008, 0x00b90009, 0x000c0008, 0x008c0008, 0x004c0008, 0x00f90009,
		0x00031007, 0x00520008, 0x00120008, 0x00a31508, 0x00231307, 0x00720008, 0x00320008, 0x00c50009,
		0x000b1107, 0x00620008, 0x00220008, 0x00a50009, 0x00020008, 0x00820008, 0x00420008, 0x00e50009,
		0x00071007, 0x005a0008, 0x001a0008, 0x00950009, 0x00431407, 0x007a0008, 0x003a0008, 0x00d50009,
		0x00131207, 0x006a0008, 0x002a0008, 0x00b50009, 0x000a0008, 0x008a0008, 0x004a0008, 0x00f50009,
		0x00051007, 0x00560008, 0x00160008, 0x00004008, 0x00331307, 0x00760008, 0x00360008, 0x00cd0009,
		0x000f1107, 0x00660008, 0x00260008, 0x00ad0009, 0x00060008, 0x00860008, 0x00460008, 0x00ed0009,
		0x00091007, 0x005e0008, 0x001e0008, 0x009d0009, 0x00631407, 0x007e0008, 0x003e0008, 0x00dd0009,
		0x001b1207, 0x006e0008, 0x002e0008, 0x00bd0009, 0x000e0008, 0x008e0008, 0x004e0008, 0x00fd0009,
		0x00002007, 0x00510008, 0x00110008, 0x00831508, 0x001f1207, 0x00710008, 0x00310008, 0x00c30009,
		0x000a1007, 0x00610008, 0x00210008, 0x00a30009, 0x00010008, 0x00810008, 0x00410008, 0x00e30009,
		0x00061007, 0x00590008, 0x00190008, 0x00930009, 0x003b1307, 0x00790008, 0x00390008, 0x00d30009,
		0x00111107, 0x00690008, 0x00290008, 0x00b30009, 0x00090008, 0x00890008, 0x00490008, 0x00f30009,
		0x00041007, 0x00550008, 0x00150008, 0x01021008, 0x002b1307, 0x00750008, 0x00350008, 0x00cb0009,
		0x000d1107, 0x00650008, 0x00250008, 0x00ab0009, 0x00050008, 0x00850008, 0x00450008, 0x00eb0009,
		0x00081007, 0x005d0008, 0x001d0008, 0x009b0009, 0x00531407, 0x007d0008, 0x003d0008, 0x00db0009,
		0x00171207, 0x006d0008, 0x002d0008, 0x00bb0009, 0x000d0008, 0x008d0008, 0x004d0008, 0x00fb0009,
		0x00031007, 0x00530008, 0x00130008, 0x00c31508, 0x00231307, 0x00730008, 0x00330008, 0x00c70009,
		0x000b1107, 0x00630008, 0x00230008, 0x00a70009, 0x00030008, 0x00830008, 0x00430008, 0x00e70009,
		0x00071007, 0x005b0008, 0x001b0008, 0x00970009, 0x00431407, 0x007b0008, 0x003b0008, 0x00d70009,
		0x00131207, 0x006b0008, 0x002b0008, 0x00b70009, 0x000b0008, 0x008b0008, 0x004b0008, 0x00f70009,
		0x00051007, 0x00570008, 0x00170008, 0x00004008, 0x00331307, 0x00770008, 0x00370008, 0x00cf0009,
		0x000f1107, 0x00670008, 0x00270008, 0x00af0009, 0x00070008, 0x00870008, 0x00470008, 0x00ef0009,
		0x00091007, 0x005f0008, 0x001f0008, 0x009f0009, 0x00631407, 0x007f0008, 0x003f0008, 0x00df0009,
		0x001b1207, 0x006f0008, 0x002f0008, 0x00bf0009, 0x000f0008, 0x008f0008, 0x004f0008, 0x00ff0009,
	};
	static const struct mk_zi_code_ c = {
		fast, MK_ZI_LBITS,
		{ 0, 0, 0, 0, 0, 0, 0, 0, 48, 400, 1024, 2048, 4096, 8192, 16384, 32768 },
		{ 0, 0, 0, 0, 0, 0, 0, 24, 152, 112, 0, 0, 0, 0, 0, 0 },
		{ 0, 0, 0, 0, 0, 0, 0, 0, 24, 176, 288, 288, 288, 288, 288, 288 },
		{
			0x00002007, 0x00031007, 0x00041007, 0x00051007, 0x00061007, 0x00071007, 0x00081007, 0x00091007,
			0x000a1007, 0x000b1107, 0x000d1107, 0x000f1107, 0x00111107, 0x00131207, 0x00171207, 0x001b1207,
			0x001f1207, 0x00231307, 0x002b1307, 0x00331307, 0x003b1307, 0x00431407, 0x00531407, 0x00631407,
			0x00000008, 0x00010008, 0x00020008, 0x00030008, 0x00040008, 0x00050008, 0x00060008, 0x00070008,
			0x00080008, 0x00090008, 0x000a0008, 0x000b0008, 0x000c0008, 0x000d0008, 0x000e0008, 0x000f0008,
			0x00100008, 0x00110008, 0x00120008, 0x00130008, 0x00140008, 0x00150008, 0x00160008, 0x00170008,
			0x00180008, 0x00190008, 0x001a0008, 0x001b0008, 0x001c0008, 0x001d0008, 0x001e0008, 0x001f0008,
			0x00200008, 0x00210008, 0x00220008, 0x00230008, 0x00240008, 0x00250008, 0x00260008, 0x00270008,
			0x00280008, 0x00290008, 0x002a0008, 0x002b0008, 0x002c0008, 0x002d0008, 0x002e0008, 0x002f0008,
			0x00300008, 0x00310008, 0x00320008, 0x00330008, 0x00340008, 0x00350008, 0x00360008, 0x00370008,
			0x00380008, 0x00390008, 0x003a0008, 0x003b0008, 0x003c0008, 0x003d0008, 0x003e0008, 0x003f0008,
			0x00400008, 0x00410008, 0x00420008, 0x00430008, 0x00440008, 0x00450008, 0x00460008, 0x00470008,
			0x00480008, 0x00490008, 0x004a0008, 0x004b0008, 0x004c0008, 0x004d0008, 0x004e0008, 0x004f0008,
			0x00500008, 0x00510008, 0x00520008, 0x00530008, 0x00540008, 0x00550008, 0x00560008, 0x00570008,
			0x00580008, 0x00590008, 0x005a0008, 0x005b0008, 0x005c0008, 0x005d0008, 0x005e0008, 0x005f0008,
			0x00600008, 0x00610008, 0x00620008, 0x00630008, 0x00640008, 0x00650008, 0x00660008, 0x00670008,
			0x00680008, 0x00690008, 0x006a0008, 0x006b0008, 0x006c0008, 0x006d0008, 0x006e0008, 0x006f0008,
			0x00700008, 0x00710008, 0x00720008, 0x00730008, 0x00740008, 0x00750008, 0x00760008, 0x00770008,
			0x00780008, 0x00790008, 0x007a0008, 0x007b0008, 0x007c0008, 0x007d0008, 0x007e0008, 0x007f0008,
			0x00800008, 0x00810008, 0x00820008, 0x00830008, 0x00840008, 0x00850008, 0x00860008, 0x00870008,
			0x00880008, 0x00890008, 0x008a0008, 0x008b0008, 0x008c0008, 0x008d0008, 0x008e0008, 0x008f0008,
			0x00731408, 0x00831508, 0x00a31508, 0x00c31508, 0x00e31508, 0x01021008, 0x00004008, 0x00004008,
			0x00900009, 0x00910009, 0x00920009, 0x00930009, 0x00940009, 0x00950009, 0x00960009, 0x00970009,
			0x00980009, 0x00990009, 0x009a0009, 0x009b0009, 0x009c0009, 0x009d0009, 0x009e0009, 0x009f0009,
			0x00a00009, 0x00a10009, 0x00a20009, 0x00a30009, 0x00a40009, 0x00a50009, 0x00a60009, 0x00a70009,
			0x00a80009, 0x00a90009, 0x00aa0009, 0x00ab0009, 0x00ac0009, 0x00ad0009, 0x00ae0009, 0x00af0009,
			0x00b00009, 0x00b10009, 0x00b20009, 0x00b30009, 0x00b40009, 0x00b50009, 0x00b60009, 0x00b70009,
			0x00b80009, 0x00b90009, 0x00ba0009, 0x00bb0009, 0x00bc0009, 0x00bd0009, 0x00be0009, 0x00bf0009,
			0x00c00009, 0x00c10009, 0x00c20009, 0x00c30009, 0x00c40009, 0x00c50009, 0x00c60009, 0x00c70009,
			0x00c80009, 0x00c90009, 0x00ca0009, 0x00cb0009, 0x00cc0009, 0x00cd0009, 0x00ce0009, 0x00cf0009,
			0x00d00009, 0x00d10009, 0x00d20009, 0x00d30009, 0x00d40009, 0x00d50009, 0x00d60009, 0x00d70009,
			0x00d80009, 0x00d90009, 0x00da0009, 0x00db0009, 0x00dc0009, 0x00dd0009, 0x00de0009, 0x00df0009,
			0x00e00009, 0x00e10009, 0x00e20009, 0x00e30009, 0x00e40009, 0x00e50009, 0x00e60009, 0x00e70009,
			0x00e80009, 0x00e90009, 0x00ea0009, 0x00eb0009, 0x00ec0009, 0x00ed0009, 0x00ee0009, 0x00ef0009,
			0x00f00009, 0x00f10009, 0x00f20009, 0x00f30009, 0x00f40009, 0x00f50009, 0x00f60009, 0x00f70009,
			0x00f80009, 0x00f90009, 0x00fa0009, 0x00fb0009, 0x00fc0009, 0x00fd0009, 0x00fe0009, 0x00ff0009,
		}
	};

	return &c;
}

static inline const struct mk_zi_code_ *mk_zi_fixed_dist_(void)
{
	static const uint32_t fast[1 << MK_ZI_DBITS] = {
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
		0x00011005, 0x01011705, 0x00111305, 0x10011b05, 0x00051105, 0x04011905, 0x00411505, 0x40011d05,
		0x00031005, 0x02011805, 0x00211405, 0x20011c05, 0x00091205, 0x08011a05, 0x00811605, 0x00004005,
		0x00021005, 0x01811705, 0x00191305, 0x18011b05, 0x00071105, 0x06011905, 0x00611505, 0x60011d05,
		0x00041005, 0x03011805, 0x00311405, 0x30011c05, 0x000d1205, 0x0c011a05, 0x00c11605, 0x00004005,
	};
	static const struct mk_zi_code_ c = {
		fast, MK_ZI_DBITS,
		{ 0, 0, 0, 0, 0, 0, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768 },
		{ 0, 0, 0, 0, 0, 32, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
		{ 0, 0, 0, 0, 0, 0, 32, 32, 32, 32, 32, 32, 32, 32, 32, 32 },
		{
			0x00011005, 0x00021005, 0x00031005, 0x00041005, 0x00051105, 0x00071105, 0x00091205, 0x000d1205,
			0x00111305, 0x00191305, 0x00211405, 0x00311405, 0x00411505, 0x00611505, 0x00811605, 0x00c11605,
			0x01011705, 0x01811705, 0x02011805, 0x03011805, 0x04011905, 0x06011905, 0x08011a05, 0x0c011a05,
			0x10011b05, 0x18011b05, 0x20011c05, 0x30011c05, 0x40011d05, 0x60011d05, 0x00004005, 0x00004005,
		}
	};

	return &c;
}

static inline uint32_t mk_zi_tmpl_cl_(unsigned s)
{
	return MK_ZI_ENT(MK_ZI_K_LIT, 0, s);
}

static inline uint32_t mk_zi_tmpl_lit_(unsigned s)
{
	if (s < 256)
		return MK_ZI_ENT(MK_ZI_K_LIT, 0, s);
	if (s == 256)
		return MK_ZI_ENT(MK_ZI_K_EOB, 0, 0);
	if (s < 286)
		return MK_ZI_ENT(MK_ZI_K_BASE, mk_zi_len_extra_[s - 257], mk_zi_len_base_[s - 257]);
	return MK_ZI_ENT(MK_ZI_K_BAD, 0, 0);
}

static inline uint32_t mk_zi_tmpl_dist_(unsigned s)
{
	return s < 30 ? MK_ZI_ENT(MK_ZI_K_BASE, mk_zi_dist_extra_[s], mk_zi_dist_base_[s]) : MK_ZI_ENT(MK_ZI_K_BAD, 0, 0);
}

/* The low n bits of x (n at most 16) in reverse order: a code is sent most significant bit first. */
static inline unsigned mk_zi_rev_(unsigned x, unsigned n)
{
	x = (x & 0x5555) << 1 | (x >> 1 & 0x5555);
	x = (x & 0x3333) << 2 | (x >> 2 & 0x3333);
	x = (x & 0x0f0f) << 4 | (x >> 4 & 0x0f0f);
	x = (x & 0x00ff) << 8 | (x >> 8 & 0x00ff);
	return x >> (16 - n);
}

/*
 * Builds c over fast (1 << bits entries) from the code lengths of symbols 0 to n-1, 0 meaning unused, assigning
 * codes as RFC 1951 section 3.2.2 does. Returns 0, or -1 for a set the header comment refuses; empty_ok accepts a
 * set with no codes.
 */
static inline int mk_zi_build_(struct mk_zi_code_ *c, uint32_t *fast, unsigned bits, const unsigned char *len, unsigned n,
		 uint32_t (*tmpl)(unsigned), int empty_ok)
{
	unsigned cnt[MK_ZI_MAXLEN + 1] = { 0 }, next[MK_ZI_MAXLEN + 1], code = 0, total = 0, size = 1u << bits, s, l, k, i;
	long left = 1;

	for (s = 0; s < n; s++)
		cnt[len[s]]++;
	cnt[0] = 0;
	for (l = 1; l <= MK_ZI_MAXLEN; l++) {
		left = 2 * left - (long)cnt[l];
		if (left < 0)
			return -1;
		total += cnt[l];
	}
	if (left > 0 && !(total == 1 && cnt[1] == 1) && !(total == 0 && empty_ok))
		return -1;
	c->fast = fast;
	c->bits = bits;
	for (l = 1, k = 0; l <= MK_ZI_MAXLEN; l++) {
		code = (code + cnt[l - 1]) << 1;
		c->first[l] = code;
		c->count[l] = cnt[l];
		c->start[l] = next[l] = k;
		k += cnt[l];
	}
	for (s = 0; s < n; s++)
		if (len[s])
			c->ent[next[len[s]]++] = tmpl(s) | len[s];
	if (left > 0)
		for (i = 0; i < size; i++)
			fast[i] = MK_ZI_ENT(MK_ZI_K_BAD, 0, 0);
	for (l = 1; l <= MK_ZI_MAXLEN; l++)
		for (k = 0; k < cnt[l]; k++) {
			code = c->first[l] + k;
			if (l <= bits) {
				for (i = mk_zi_rev_(code, l); i < size; i += 1u << l)
					fast[i] = c->ent[c->start[l] + k];
			} else {
				code >>= l - bits;
				fast[mk_zi_rev_(code, bits)] = MK_ZI_ENT(MK_ZI_K_LONG, 0, code);
			}
		}
	return 0;
}

/*
 * The entry for a code longer than c's index bits, given the MK_ZI_K_LONG entry e that its first bits found and at least
 * MK_ZI_MAXLEN bits in bb. It extends the code a bit at a time until it falls inside one length's range of codes.
 */
static inline uint32_t mk_zi_long_code_(const struct mk_zi_code_ *c, uint32_t e, uint64_t bb)
{
	unsigned code = MK_ZI_E_VAL(e), l, i;

	for (l = c->bits + 1; l <= MK_ZI_MAXLEN; l++) {
		code = code << 1 | (unsigned)(bb >> (l - 1) & 1);
		i = code - c->first[l];
		if (i < c->count[l])
			return c->ent[c->start[l] + i];
	}
	return MK_ZI_ENT(MK_ZI_K_BAD, 0, 0);
}

/*
 * Makes room in the output for want more bytes after pos, growing it geometrically, but never past capmax, the
 * most this stream can need. That bound is what lets an output of nearly the stated maximum fit in memory without
 * a doubling overshoot. Returns 0, or -1 with room set when a fixed out is too small or grow refuses.
 */
static inline int mk_zi_reserve_(struct mk_zi_inf_ *s, size_t want)
{
	mk_zlib_out *b = s->out;
	size_t need, cap;
	void *p;

	if (want > SIZE_MAX - s->pos) {
		s->room = 1;
		return -1;
	}
	need = s->pos + want;
#if defined(MK_MUTATE) && MK_MUTATE == 4063
	if (need <= b->cap + !b->grow)
#else
	if (need <= b->cap)
#endif
		return 0;
	if (!b->grow) {
		s->room = 1;
		return -1;
	}
	cap = b->cap > SIZE_MAX / 2 ? SIZE_MAX : b->cap * 2;
	if (cap < 256)
		cap = 256;
	if (cap > s->capmax)
		cap = s->capmax;
	if (cap < need)
		cap = need;
	p = b->grow(b->ctx, b->p, cap);
	if (!p) {
		s->room = 1;
		return -1;
	}
	b->p = (unsigned char *)p;
	b->cap = cap;
	return 0;
}

/* Room for the fast loop, which is only a shortcut: no room for it is no refusal. */
static inline int mk_zi_fast_room_(struct mk_zi_inf_ *s)
{
	int r = mk_zi_reserve_(s, MK_ZI_FAST_ROOM + 1);

#if !(defined(MK_MUTATE) && MK_MUTATE == 4064)
	s->room = 0;
#endif
	return !r;
}

/*
 * Tops the bit buffer up to at least 49 bits. Past the end of the input it adds zero bits and counts them in ghost,
 * so that a code near the end can still be looked up; consuming any of them means the input ended early.
 */
static inline void mk_zi_refill_(struct mk_zi_inf_ *s)
{
	while (s->nb <= 48) {
		if (s->in < s->end)
			s->bb |= (uint64_t)*s->in++ << s->nb;
		else
			s->ghost += 8;
		s->nb += 8;
	}
}

static inline int mk_zi_drop_(struct mk_zi_inf_ *s, unsigned k)
{
	s->bb >>= k;
	s->nb -= k;
	return s->nb < s->ghost ? -1 : 0;
}

/* The next k bits (k at most 32) as a number, least significant bit first. */
static inline int mk_zi_getbits_(struct mk_zi_inf_ *s, unsigned k, unsigned *v)
{
	if (s->nb < k)
		mk_zi_refill_(s);
	*v = (unsigned)(s->bb & ((UINT64_C(1) << k) - 1));
	return mk_zi_drop_(s, k);
}

/* The next symbol of code c, as its entry; -1 for a bit pattern that is no code or a symbol that never occurs. */
static inline int mk_zi_getsym_(struct mk_zi_inf_ *s, const struct mk_zi_code_ *c, uint32_t *e)
{
	uint32_t x;

	if (s->nb < MK_ZI_MAXLEN)
		mk_zi_refill_(s);
	x = c->fast[s->bb & ((1u << c->bits) - 1)];
	if (MK_ZI_E_KIND(x) == MK_ZI_K_LONG)
		x = mk_zi_long_code_(c, x, s->bb);
	if (MK_ZI_E_KIND(x) == MK_ZI_K_BAD)
		return -1;
	*e = x;
	return mk_zi_drop_(s, MK_ZI_E_LEN(x));
}

/* Skips to the next byte boundary and hands the whole bytes left in the bit buffer back to the input. */
static inline int mk_zi_align_(struct mk_zi_inf_ *s)
{
	if (mk_zi_drop_(s, s->nb & 7))
		return -1;
	s->in -= (s->nb - s->ghost) >> 3;
	s->bb = 0;
	s->nb = 0;
	s->ghost = 0;
	return 0;
}

/* RFC 1951 section 3.2.4. */
static inline int mk_zi_stored_(struct mk_zi_inf_ *s)
{
	size_t n;
	unsigned len, nlen;

	if (mk_zi_align_(s) || s->end - s->in < 4)
		return -1;
	len = s->in[0] | (unsigned)s->in[1] << 8;
	nlen = s->in[2] | (unsigned)s->in[3] << 8;
	if (len != (~nlen & 0xffff))
		return -1;
	s->in += 4;
	n = len;
	if ((size_t)(s->end - s->in) < n || n > s->lim - s->pos)
		return -1;
	if (mk_zi_reserve_(s, n + 1))
		return -1;
	memcpy(s->out->p + s->pos, s->in, n);
	s->pos += n;
	s->in += n;
	return 0;
}

/* RFC 1951 section 3.2.7: reads the code lengths and builds s->lit and s->dist. */
static inline int mk_zi_dynamic_(struct mk_zi_inf_ *s)
{
	unsigned char len[286 + 30], cl[19] = { 0 }, fill;
	unsigned hlit, hdist, hclen, n, i, v, rep;
	uint32_t e;

	if (mk_zi_getbits_(s, 5, &hlit) || mk_zi_getbits_(s, 5, &hdist) || mk_zi_getbits_(s, 4, &hclen))
		return -1;
	hlit += 257;
	hdist += 1;
	hclen += 4;
	if (hlit > 286 || hdist > 30)
		return -1;
	for (i = 0; i < hclen; i++) {
		if (mk_zi_getbits_(s, 3, &v))
			return -1;
		cl[mk_zi_cl_order_[i]] = (unsigned char)v;
	}
	if (mk_zi_build_(&s->cl, s->cfast, MK_ZI_CBITS, cl, 19, mk_zi_tmpl_cl_, 0))
		return -1;
	n = hlit + hdist;
	for (i = 0; i < n;) {
		if (mk_zi_getsym_(s, &s->cl, &e))
			return -1;
		v = MK_ZI_E_VAL(e);
		if (v < 16) {
			len[i++] = (unsigned char)v;
			continue;
		}
		if (v == 16) {
			if (!i || mk_zi_getbits_(s, 2, &rep))
				return -1;
			rep += 3;
			fill = len[i - 1];
		} else if (v == 17) {
			if (mk_zi_getbits_(s, 3, &rep))
				return -1;
			rep += 3;
			fill = 0;
		} else {
			if (mk_zi_getbits_(s, 7, &rep))
				return -1;
			rep += 11;
			fill = 0;
		}
		if (rep > n - i)
			return -1;
		memset(len + i, fill, rep);
		i += rep;
	}
	if (!len[256])
		return -1;
	if (mk_zi_build_(&s->lit, s->lfast, MK_ZI_LBITS, len, hlit, mk_zi_tmpl_lit_, 0) ||
	    mk_zi_build_(&s->dist, s->dfast, MK_ZI_DBITS, len + hlit, hdist, mk_zi_tmpl_dist_, 1))
		return -1;
	return 0;
}

static inline uint64_t mk_zi_load64_(const unsigned char *p)
{
	return (uint64_t)p[0] | (uint64_t)p[1] << 8 | (uint64_t)p[2] << 16 | (uint64_t)p[3] << 24 |
	       (uint64_t)p[4] << 32 | (uint64_t)p[5] << 40 | (uint64_t)p[6] << 48 | (uint64_t)p[7] << 56;
}

/*
 * Copies a match of len bytes from dist back. For dist of 8 or more it copies whole chunks, which may write up to 15
 * bytes past the match; the caller has made room for that. Each chunk reads only bytes already written.
 */
static inline void mk_zi_copy_fast_(unsigned char *d, size_t dist, unsigned len)
{
	const unsigned char *src = d - dist;
	unsigned char *e = d + len;

	if (dist >= 16) {
		do {
			memcpy(d, src, 16);
			d += 16;
			src += 16;
		} while (d < e);
	} else if (dist >= 8) {
		do {
			memcpy(d, src, 8);
			d += 8;
			src += 8;
		} while (d < e);
	} else if (dist == 1) {
		memset(d, *src, len);
	} else {
		do
			*d++ = *src++;
		while (d < e);
	}
}

/*
 * Decodes symbols while 8 input bytes remain, so that one 8-byte load refills the bit buffer with enough for a whole
 * length and distance (at most 48 bits), and while the buffer has MK_ZI_FAST_ROOM bytes of room, so that no write needs a
 * check of its own. The refill keeps nb between 56 and 63 and fills every bit above nb with the input's next bits,
 * which later refills OR in again unchanged; so at least 16 valid bits remain after a symbol, and the next symbol's
 * entry is looked up before the refill rather than after it, keeping the refill off the path from one lookup to the
 * next. The bits above nb are cleared on the way out. Returns 0 at the end of the block, 1 when it stops for input
 * or room, -1 for bad data.
 */
static inline int mk_zi_fast_(struct mk_zi_inf_ *s, const struct mk_zi_code_ *lc, const struct mk_zi_code_ *dc)
{
	const unsigned char *in = s->in, *last = s->end - 8;
	const uint32_t *lt = lc->fast, *dt = dc->fast;
	unsigned char *out = s->out->p;
	uint64_t bb = s->bb;
	size_t pos = s->pos, start = s->start, lim = s->lim, stop, dist;
	unsigned nb = s->nb, len;
	uint32_t e;
	int r = 1;

	stop = s->out->cap - MK_ZI_FAST_ROOM;
	if (stop > lim)
		stop = lim;
	if (in > last || pos >= stop)
		return 1;
	bb |= mk_zi_load64_(in) << nb;
	in += (63 - nb) >> 3;
	nb |= 56;
	e = lt[bb & ((1u << MK_ZI_LBITS) - 1)];
	for (;;) {
		if (MK_ZI_E_KIND(e) == MK_ZI_K_LONG)
			e = mk_zi_long_code_(lc, e, bb);
		if (MK_ZI_E_KIND(e) == MK_ZI_K_LIT) {
			bb >>= MK_ZI_E_LEN(e);
			nb -= MK_ZI_E_LEN(e);
			out[pos++] = (unsigned char)MK_ZI_E_VAL(e);
		} else if (MK_ZI_E_KIND(e) == MK_ZI_K_BASE) {
			len = MK_ZI_E_VAL(e) + (unsigned)(bb >> MK_ZI_E_LEN(e) & ((1u << MK_ZI_E_EXTRA(e)) - 1));
			bb >>= MK_ZI_E_LEN(e) + MK_ZI_E_EXTRA(e);
			nb -= MK_ZI_E_LEN(e) + MK_ZI_E_EXTRA(e);
			e = dt[bb & ((1u << MK_ZI_DBITS) - 1)];
			if (MK_ZI_E_KIND(e) == MK_ZI_K_LONG)
				e = mk_zi_long_code_(dc, e, bb);
			if (MK_ZI_E_KIND(e) != MK_ZI_K_BASE) {
				r = -1;
				break;
			}
			dist = MK_ZI_E_VAL(e) + (size_t)(bb >> MK_ZI_E_LEN(e) & ((1u << MK_ZI_E_EXTRA(e)) - 1));
			bb >>= MK_ZI_E_LEN(e) + MK_ZI_E_EXTRA(e);
			nb -= MK_ZI_E_LEN(e) + MK_ZI_E_EXTRA(e);
			if (dist > pos - start || len > lim - pos) {
				r = -1;
				break;
			}
			mk_zi_copy_fast_(out + pos, dist, len);
			pos += len;
		} else {
			r = -1;
			if (MK_ZI_E_KIND(e) == MK_ZI_K_EOB) {
				bb >>= MK_ZI_E_LEN(e);
				nb -= MK_ZI_E_LEN(e);
				r = 0;
			}
			break;
		}
		if (in > last || pos >= stop)
			break;
		e = lt[bb & ((1u << MK_ZI_LBITS) - 1)];
		bb |= mk_zi_load64_(in) << nb;
		in += (63 - nb) >> 3;
		nb |= 56;
	}
	s->in = in;
	s->bb = bb & ((UINT64_C(1) << nb) - 1);
	s->nb = nb;
	s->pos = pos;
	return r;
}

/* Decodes one block's symbols with codes lc and dc, up to and including end-of-block. */
static inline int mk_zi_codes_(struct mk_zi_inf_ *s, const struct mk_zi_code_ *lc, const struct mk_zi_code_ *dc)
{
	const unsigned char *src;
	unsigned char *d;
	unsigned v, len;
	size_t dist;
	uint32_t e;
	int r;

	for (;;) {
		if (s->end - s->in >= 8 && s->pos < s->lim && mk_zi_fast_room_(s)) {
			r = mk_zi_fast_(s, lc, dc);
			if (r <= 0)
				return r;
		}
		if (mk_zi_getsym_(s, lc, &e))
			return -1;
		if (MK_ZI_E_KIND(e) == MK_ZI_K_LIT) {
			if (s->pos == s->lim)
				return -1;
			if (mk_zi_reserve_(s, 2))
				return -1;
			s->out->p[s->pos++] = (unsigned char)MK_ZI_E_VAL(e);
			continue;
		}
		if (MK_ZI_E_KIND(e) == MK_ZI_K_EOB)
			return 0;
		if (mk_zi_getbits_(s, MK_ZI_E_EXTRA(e), &v))
			return -1;
		len = MK_ZI_E_VAL(e) + v;
		if (mk_zi_getsym_(s, dc, &e) || mk_zi_getbits_(s, MK_ZI_E_EXTRA(e), &v))
			return -1;
		dist = MK_ZI_E_VAL(e) + (size_t)v;
		if (dist > s->pos - s->start || len > s->lim - s->pos)
			return -1;
		if (mk_zi_reserve_(s, (size_t)len + 1))
			return -1;
		d = s->out->p + s->pos;
		src = d - dist;
		if (dist >= len)
			memcpy(d, src, len);
		else
			for (v = 0; v < len; v++)
				d[v] = src[v];
		s->pos += len;
	}
}

/* Sets s up to append to out, at most max bytes, from in up to end; -1 when out has no room for the closing zero. */
static inline int mk_zi_begin_(struct mk_zi_inf_ *s, mk_zlib_out *out, const unsigned char *in,
			       const unsigned char *end, size_t max)
{
	s->in = in;
	s->end = end;
	s->bb = 0;
	s->nb = s->ghost = 0;
	s->room = 0;
	s->out = out;
#if defined(MK_MUTATE) && MK_MUTATE == 4061
	s->start = 0;
	s->pos = out->len;
#else
	s->start = s->pos = out->len;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 4062
	(void)max;
	s->lim = SIZE_MAX;
#else
	s->lim = max > SIZE_MAX - s->start ? SIZE_MAX : s->start + max;
#endif
	s->capmax = s->lim > SIZE_MAX - MK_ZI_FAST_ROOM - 1 ? SIZE_MAX : s->lim + MK_ZI_FAST_ROOM + 1;
	return mk_zi_reserve_(s, 1);
}

/* The blocks of one raw DEFLATE stream, up to the final one, then the bit buffer's whole bytes handed back. */
static inline int mk_zi_blocks_(struct mk_zi_inf_ *s)
{
	unsigned final, type;
	int r;

	do {
		if (mk_zi_getbits_(s, 1, &final) || mk_zi_getbits_(s, 2, &type))
			r = -1;
		else if (type == 0)
			r = mk_zi_stored_(s);
		else if (type == 1)
			r = mk_zi_codes_(s, mk_zi_fixed_lit_(), mk_zi_fixed_dist_());
		else if (type == 2)
			r = mk_zi_dynamic_(s) ? -1 : mk_zi_codes_(s, &s->lit, &s->dist);
		else
			r = -1;
	} while (!r && !final);
	return r || mk_zi_align_(s) ? -1 : 0;
}

/* After a stream that ends k bytes past s->in: its length into *used, or, with used NULL, -1 unless it ends at end. */
static inline int mk_zi_used_(const struct mk_zi_inf_ *s, size_t k, const unsigned char *in, size_t *used)
{
	if ((size_t)(s->end - s->in) < k)
		return -1;
	if (!used)
		return s->in + k == s->end ? 0 : -1;
#if defined(MK_MUTATE) && MK_MUTATE == 4072
	*used = (size_t)(s->in + k - in) + (k == 0);
#else
	*used = (size_t)(s->in + k - in);
#endif
	return 0;
}

/* The end of a call: out->len after the output, a zero byte after it, and the result. */
static inline int mk_zi_end_(struct mk_zi_inf_ *s, int r)
{
	s->out->len = s->pos;
	s->out->p[s->pos] = 0;
	return !r ? 0 : s->room ? MK_ZLIB_ROOM : MK_ZLIB_BAD;
}

static inline uint32_t mk_zi_be32_(const unsigned char *p)
{
	return (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3];
}

static inline uint32_t mk_zi_le32_(const unsigned char *p)
{
	return (uint32_t)p[3] << 24 | (uint32_t)p[2] << 16 | (uint32_t)p[1] << 8 | p[0];
}

/* A raw DEFLATE stream (RFC 1951) at the start of in[0..n). */
static inline int mk_zlib_inflate_raw(mk_zlib_out *out, const void *in, size_t n, size_t max, size_t *used)
{
	const unsigned char *p = (const unsigned char *)in;
	struct mk_zi_inf_ s;
	int r;

	if (!n)
		return MK_ZLIB_BAD;
	if (mk_zi_begin_(&s, out, p, p + n, max))
		return MK_ZLIB_ROOM;
	r = mk_zi_blocks_(&s);
	if (!r)
		r = mk_zi_used_(&s, 0, p, used);
	return mk_zi_end_(&s, r);
}

/* A zlib stream (RFC 1950) at the start of in[0..n), its Adler-32 trailer checked. */
static inline int mk_zlib_inflate(mk_zlib_out *out, const void *in, size_t n, size_t max, size_t *used)
{
	const unsigned char *p = (const unsigned char *)in;
	struct mk_zi_inf_ s;
	int r;

#if defined(MK_MUTATE) && MK_MUTATE == 4066
	if (n < 2 || (p[0] & 15) != 8 || p[0] >> 4 > 7 || (p[0] << 8 | p[1]) % 31)
#else
	if (n < 2 || (p[0] & 15) != 8 || p[0] >> 4 > 7 || (p[0] << 8 | p[1]) % 31 || p[1] & 0x20)
#endif
		return MK_ZLIB_BAD;
	if (mk_zi_begin_(&s, out, p + 2, p + n, max))
		return MK_ZLIB_ROOM;
	r = mk_zi_blocks_(&s);
	if (!r && s.end - s.in < 4)
		r = -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 4065)
	if (!r && mk_zlib_adler32(out->p + s.start, s.pos - s.start) != mk_zi_be32_(s.in))
		r = -1;
#endif
	if (!r)
		r = mk_zi_used_(&s, 4, p, used);
	return mk_zi_end_(&s, r);
}

/* The length of the gzip header (RFC 1952 section 2.3) at the start of p[0..n), or 0 for one refused. */
static inline size_t mk_zi_gzip_head_(const unsigned char *p, size_t n)
{
	size_t i = 10, k;
	unsigned flg;

	if (n < 10 || p[0] != 0x1f || p[1] != 0x8b || p[2] != 8)
		return 0;
	flg = p[3];
#if !(defined(MK_MUTATE) && MK_MUTATE == 4067)
	if (flg & 0xe0)
		return 0;
#endif
	if (flg & 4) {
		if (n - i < 2)
			return 0;
		k = (size_t)p[i] | (size_t)p[i + 1] << 8;
		i += 2;
		if (n - i < k)
			return 0;
		i += k;
	}
#if defined(MK_MUTATE) && MK_MUTATE == 4068
	for (k = 16; k <= 16; k <<= 1)
#else
	for (k = 8; k <= 16; k <<= 1)
#endif
		if (flg & k) {
			while (i < n && p[i])
				i++;
			if (i == n)
				return 0;
			i++;
		}
	if (flg & 2) {
		if (n - i < 2)
			return 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 4069)
		if ((mk_zlib_crc32(0, p, i) & 0xffff) != ((unsigned)p[i] | (unsigned)p[i + 1] << 8))
			return 0;
#endif
		i += 2;
	}
	return i;
}

/* One gzip member (RFC 1952) at the start of in[0..n), its CRC-32 and length trailer checked. A file of several
   members is read by calling again at *used. */
static inline int mk_zlib_gunzip(mk_zlib_out *out, const void *in, size_t n, size_t max, size_t *used)
{
	const unsigned char *p = (const unsigned char *)in;
	struct mk_zi_inf_ s;
	size_t h = mk_zi_gzip_head_(p, n);
	int r;

	if (!h || h == n)
		return MK_ZLIB_BAD;
	if (mk_zi_begin_(&s, out, p + h, p + n, max))
		return MK_ZLIB_ROOM;
	r = mk_zi_blocks_(&s);
	if (!r && s.end - s.in < 8)
		r = -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 4071)
	if (!r && mk_zlib_crc32(0, out->p + s.start, s.pos - s.start) != mk_zi_le32_(s.in))
		r = -1;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 4070)
	if (!r && (uint32_t)(s.pos - s.start) != mk_zi_le32_(s.in + 4))
		r = -1;
#endif
	if (!r)
		r = mk_zi_used_(&s, 8, p, used);
	return mk_zi_end_(&s, r);
}

/*
 * The encoder: DEFLATE (RFC 1951), LZ77 over the 32 KiB window, found through hash chains with one step of lazy
 * matching (as zlib's default level does), then each block of up to 16384 symbols sent as whichever of stored, fixed
 * or dynamic Huffman is the shortest. Input of UINT32_MAX - 1 bytes or more is sent as stored blocks, since the hash
 * chains hold 32-bit positions.
 */
enum { MK_ZD_WSIZE = 32768, MK_ZD_HBITS = 15, MK_ZD_MAXCHAIN = 128, MK_ZD_LAZY = 32, MK_ZD_MAXMATCH = 258, MK_ZD_TOOFAR = 4096, MK_ZD_BLOCK = 16384 };

struct mk_zd_block_ {
	uint16_t len[MK_ZD_BLOCK], dist[MK_ZD_BLOCK]; /* dist 0: len is a literal byte */
	size_t n;
};

/* The encoder's work space, the caller's: one call at a time each. */
typedef struct mk_zlib_work {
	struct mk_zd_block_ b;
	uint32_t head[(size_t)1 << MK_ZD_HBITS], prev[MK_ZD_WSIZE];
	unsigned char lsym[MK_ZD_MAXMATCH + 1], dsym[MK_ZD_WSIZE + 1];
} mk_zlib_work;

/* RFC 1951 section 3.2.5: base and extra bits of length codes 257..285 and of distance codes 0..29. */
static const short mk_zd_lbase_[29] = { 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
	131, 163, 195, 227, 258 };
static const short mk_zd_lext_[29] = { 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0 };
static const short mk_zd_dbase_[30] = { 1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
	2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577 };
static const short mk_zd_dext_[30] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
	13 };

/*
 * The bit writer: bits go out least significant first, whole bytes appended to out. A write out refuses sets err,
 * and every later write is dropped.
 */
struct mk_zd_bitw_ {
	mk_zlib_out *out;
	uint64_t v;
	int n, err;
	const unsigned char *lsym, *dsym;
};

/* Appends p[0..n) to out, growing it through grow if it has one; -1 when there is no room. */
static inline int mk_zd_append_(mk_zlib_out *o, const void *p, size_t n)
{
	size_t cap;
	void *q;

	if (n > SIZE_MAX - o->len)
		return -1;
	if (o->len + n > o->cap) {
		if (!o->grow)
			return -1;
		cap = o->cap > SIZE_MAX / 2 ? SIZE_MAX : o->cap * 2;
		if (cap < 256)
			cap = 256;
		if (cap < o->len + n)
			cap = o->len + n;
		q = o->grow(o->ctx, o->p, cap);
		if (!q)
			return -1;
		o->p = (unsigned char *)q;
		o->cap = cap;
	}
	if (n)
		memcpy(o->p + o->len, p, n);
	o->len += n;
	return 0;
}

static inline void mk_zd_add_(struct mk_zd_bitw_ *w, const void *p, size_t n)
{
	if (!w->err && mk_zd_append_(w->out, p, n))
		w->err = 1;
}

static inline void mk_zd_addc_(struct mk_zd_bitw_ *w, int c)
{
	unsigned char ch = (unsigned char)c;

	mk_zd_add_(w, &ch, 1);
}

static inline void mk_zd_put_(struct mk_zd_bitw_ *w, uint32_t v, int n)
{
	w->v |= (uint64_t)v << w->n;
	w->n += n;
	while (w->n >= 8) {
		mk_zd_addc_(w, (int)(w->v & 0xff));
		w->v >>= 8;
		w->n -= 8;
	}
}

/* The length symbol of each length 3-258 and the distance symbol of each distance 1-32768, into the work space. */
static inline void mk_zd_sym_tables_(mk_zlib_work *k)
{
	int c, i;

	for (c = 0; c < 29; c++)
		for (i = mk_zd_lbase_[c]; i <= MK_ZD_MAXMATCH && (c == 28 || i < mk_zd_lbase_[c + 1]); i++)
			k->lsym[i] = (unsigned char)c;
	for (c = 0; c < 30; c++)
		for (i = mk_zd_dbase_[c]; i <= MK_ZD_WSIZE && (c == 29 || i < mk_zd_dbase_[c + 1]); i++)
			k->dsym[i] = (unsigned char)c;
}

struct mk_zd_hnode_ {
	uint32_t w;
	int sym, parent;
};

static inline int mk_zd_hnode_cmp_(const void *a, const void *b)
{
	const struct mk_zd_hnode_ *x = a, *y = b;

	return x->w != y->w ? (x->w < y->w ? -1 : 1) : x->sym - y->sym;
}

/*
 * Huffman code lengths of at most limit bits for n symbols. At least two symbols get a code (zlib does the same), so
 * every code is complete; when the tree is too deep, the frequencies are halved and it is built again.
 */
static inline void mk_zd_huff_lengths_(const uint32_t *freq, int n, int limit, unsigned char *len)
{
	struct mk_zd_hnode_ node[2 * 288];
	uint32_t f[288];
	int i, m, used = 0;

	for (i = 0; i < n; i++)
		used += (f[i] = freq[i]) != 0;
	for (i = 0; used < 2 && i < n; i++)
		if (!f[i]) {
			f[i] = 1;
			used++;
		}
	for (;;) {
		int a = 0, b, next, k, deepest = 0;

		m = 0;
		for (i = 0; i < n; i++)
			if (f[i]) {
				node[m].w = f[i];
				node[m].sym = i;
				m++;
			}
		qsort(node, (size_t)m, sizeof *node, mk_zd_hnode_cmp_);
		b = next = m;
		/* two queues: the sorted leaves, and the internal nodes, which come out in order of weight */
		for (k = 0; k < m - 1; k++) {
			int pick[2], j;

			for (j = 0; j < 2; j++)
				pick[j] = a < m && (b == next || node[a].w <= node[b].w) ? a++ : b++;
			node[next].w = node[pick[0]].w + node[pick[1]].w;
			node[next].sym = -1;
			node[pick[0]].parent = node[pick[1]].parent = next;
			next++;
		}
		node[next - 1].parent = -1;
		{
			unsigned char depth[2 * 288];

			depth[next - 1] = 0;
			for (k = next - 2; k >= 0; k--) {
				depth[k] = (unsigned char)(depth[node[k].parent] + 1);
				if (k < m && depth[k] > deepest)
					deepest = depth[k];
			}
#if defined(MK_MUTATE) && MK_MUTATE == 4076
			if (deepest <= limit + 8) {
#else
			if (deepest <= limit) {
#endif
				memset(len, 0, (size_t)n);
				for (k = 0; k < m; k++)
					len[node[k].sym] = depth[k];
				return;
			}
		}
		for (i = 0; i < n; i++)
			if (f[i])
				f[i] = (f[i] + 1) / 2;
	}
}

/* Canonical codes from lengths (RFC 1951 3.2.2), bit-reversed because deflate sends a code's top bit first. */
static inline void mk_zd_huff_codes_(const unsigned char *len, int n, uint16_t *code)
{
	int count[16] = { 0 }, next[16], bits, i, c = 0;

	for (i = 0; i < n; i++)
		count[len[i]]++;
	count[0] = 0;
	for (bits = 1; bits < 16; bits++) {
		c = (c + count[bits - 1]) << 1;
		next[bits] = c;
	}
	for (i = 0; i < n; i++) {
		int v = len[i] ? next[len[i]]++ : 0, r = 0, k;

		for (k = 0; k < len[i]; k++)
			r |= ((v >> k) & 1) << (len[i] - 1 - k);
		code[i] = (uint16_t)r;
	}
}

/* Bits the symbols take under the given code lengths, extra bits included. */
static inline uint64_t mk_zd_data_bits_(const uint32_t *lf, const uint32_t *df, const unsigned char *ll, const unsigned char *dl)
{
	uint64_t t = 0;
	int i;

	for (i = 0; i < 286; i++)
		t += (uint64_t)lf[i] * (ll[i] + (i > 256 ? mk_zd_lext_[i - 257] : 0));
	for (i = 0; i < 30; i++)
		t += (uint64_t)df[i] * (dl[i] + mk_zd_dext_[i]);
	return t;
}

static inline void mk_zd_send_data_(struct mk_zd_bitw_ *w, const struct mk_zd_block_ *b, const uint16_t *lc, const unsigned char *ll,
		      const uint16_t *dc, const unsigned char *dl)
{
	size_t i;

	for (i = 0; i < b->n; i++) {
		unsigned l = b->len[i], d = b->dist[i];

		if (!d) {
			mk_zd_put_(w, lc[l], ll[l]);
		} else {
			int s = w->lsym[l], t = w->dsym[d];

			mk_zd_put_(w, lc[257 + s], ll[257 + s]);
			mk_zd_put_(w, l - (unsigned)mk_zd_lbase_[s], mk_zd_lext_[s]);
			mk_zd_put_(w, dc[t], dl[t]);
			mk_zd_put_(w, d - (unsigned)mk_zd_dbase_[t], mk_zd_dext_[t]);
		}
	}
	mk_zd_put_(w, lc[256], ll[256]);
}

static inline void mk_zd_send_stored_(struct mk_zd_bitw_ *w, const unsigned char *in, size_t n, int last)
{
	do {
		size_t k = n < 65535 ? n : 65535;
#if defined(MK_MUTATE) && MK_MUTATE == 4077
		unsigned char h[4] = { (unsigned char)k, (unsigned char)(k >> 8), (unsigned char)~k, (unsigned char)(k >> 8) };
#else
		unsigned char h[4] = { (unsigned char)k, (unsigned char)(k >> 8), (unsigned char)~k, (unsigned char)(~k >> 8) };
#endif

		mk_zd_put_(w, last && k == n, 1);
		mk_zd_put_(w, 0, 2);
		if (w->n)
			mk_zd_put_(w, 0, 8 - w->n);
		mk_zd_add_(w, h, 4);
		mk_zd_add_(w, in, k);
		in += k;
		n -= k;
	} while (n);
}

/* The block for the raw bytes in[0..n), as stored, fixed or dynamic Huffman, whichever is shortest. */
static inline void mk_zd_send_block_(struct mk_zd_bitw_ *w, const struct mk_zd_block_ *b, const unsigned char *in, size_t n, int last)
{
	static const unsigned char order[19] = { 16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15 };
	uint32_t lf[286] = { 0 }, df[30] = { 0 }, cf[19] = { 0 };
	unsigned char ll[286], dl[30], fl[288], fd[30], cl[19], all[316], rs[316], rx[316];
	uint16_t lc[288], dc[30], cc[19];
	uint64_t fixed_bits, dyn_bits, stored_bits;
	int hlit = 286, hdist = 30, hclen = 19, total, nr = 0, i;
	size_t k;

	for (k = 0; k < b->n; k++) {
		if (!b->dist[k]) {
			lf[b->len[k]]++;
		} else {
			lf[257 + w->lsym[b->len[k]]]++;
			df[w->dsym[b->dist[k]]]++;
		}
	}
	lf[256] = 1;
	mk_zd_huff_lengths_(lf, 286, 15, ll);
	mk_zd_huff_lengths_(df, 30, 15, dl);
	while (hlit > 257 && !ll[hlit - 1])
		hlit--;
	while (hdist > 1 && !dl[hdist - 1])
		hdist--;
	/* the code lengths, run-length coded: 16 repeats the last 3-6 times, 17 and 18 are 3-10 and 11-138 zeros */
	memcpy(all, ll, (size_t)hlit);
	memcpy(all + hlit, dl, (size_t)hdist);
	total = hlit + hdist;
	for (i = 0; i < total;) {
		int v = all[i], run = 1;

		while (i + run < total && all[i + run] == v)
			run++;
		if (v == 0 && run >= 3) {
			int r = run > 138 ? 138 : run;

			rs[nr] = r >= 11 ? 18 : 17;
			rx[nr++] = (unsigned char)(r - (r >= 11 ? 11 : 3));
			i += r;
		} else if (v != 0 && run >= 4) {
			int r = run - 1 > 6 ? 6 : run - 1;

			rs[nr] = (unsigned char)v;
			rx[nr++] = 0;
			rs[nr] = 16;
			rx[nr++] = (unsigned char)(r - 3);
			i += 1 + r;
		} else {
			rs[nr] = (unsigned char)v;
			rx[nr++] = 0;
			i++;
		}
	}
	for (i = 0; i < nr; i++)
		cf[rs[i]]++;
	mk_zd_huff_lengths_(cf, 19, 7, cl);
	while (hclen > 4 && !cl[order[hclen - 1]])
		hclen--;
	dyn_bits = 3 + 5 + 5 + 4 + 3 * (uint64_t)hclen + mk_zd_data_bits_(lf, df, ll, dl);
	for (i = 0; i < nr; i++)
		dyn_bits += cl[rs[i]] + (rs[i] == 16 ? 2 : rs[i] == 17 ? 3 : rs[i] == 18 ? 7 : 0);
	for (i = 0; i < 288; i++)
		fl[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
	memset(fd, 5, sizeof fd);
	fixed_bits = 3 + mk_zd_data_bits_(lf, df, fl, fd);
	stored_bits = ((n + 65534) / 65535 + !n) * (3 + 7 + 32) + 8 * (uint64_t)n;

	if (stored_bits <= fixed_bits && stored_bits <= dyn_bits) {
		mk_zd_send_stored_(w, in, n, last);
	} else if (fixed_bits <= dyn_bits) {
		mk_zd_put_(w, (uint32_t)last, 1);
		mk_zd_put_(w, 1, 2);
		mk_zd_huff_codes_(fl, 288, lc);
		mk_zd_huff_codes_(fd, 30, dc);
		mk_zd_send_data_(w, b, lc, fl, dc, fd);
	} else {
		mk_zd_put_(w, (uint32_t)last, 1);
		mk_zd_put_(w, 2, 2);
		mk_zd_put_(w, (uint32_t)(hlit - 257), 5);
		mk_zd_put_(w, (uint32_t)(hdist - 1), 5);
		mk_zd_put_(w, (uint32_t)(hclen - 4), 4);
		for (i = 0; i < hclen; i++)
			mk_zd_put_(w, cl[order[i]], 3);
		mk_zd_huff_codes_(cl, 19, cc);
		for (i = 0; i < nr; i++) {
			mk_zd_put_(w, cc[rs[i]], cl[rs[i]]);
			if (rs[i] >= 16)
				mk_zd_put_(w, rx[i], rs[i] == 16 ? 2 : rs[i] == 17 ? 3 : 7);
		}
		mk_zd_huff_codes_(ll, 286, lc);
		mk_zd_huff_codes_(dl, 30, dc);
		mk_zd_send_data_(w, b, lc, ll, dc, dl);
	}
}

static inline uint32_t mk_zd_hash3_(const unsigned char *p)
{
	return ((uint32_t)p[0] << 10 ^ (uint32_t)p[1] << 5 ^ p[2]) & ((1u << MK_ZD_HBITS) - 1);
}

/* Longest match for in[p..] among earlier positions on its hash chain, within the window; 0 if under 3 bytes. */
static inline size_t mk_zd_longest_(const unsigned char *in, size_t n, size_t p, const uint32_t *head, const uint32_t *prev,
		      size_t *dist)
{
	size_t best = 0, max = n - p < MK_ZD_MAXMATCH ? n - p : MK_ZD_MAXMATCH;
	uint32_t c;
	int chain = MK_ZD_MAXCHAIN;

	if (max < 3)
		return 0;
	for (c = head[mk_zd_hash3_(in + p)]; c && chain--; c = prev[(c - 1) & (MK_ZD_WSIZE - 1)]) {
		size_t q = c - 1, l = 0;

		if (p - q > MK_ZD_WSIZE)
			break;
		if (in[q + best] != in[p + best])
			continue;
		while (l < max && in[q + l] == in[p + l])
			l++;
		if (l > best) {
			best = l;
			*dist = p - q;
			if (l == max)
				break;
		}
	}
	if (best < 3 || (best == 3 && *dist > MK_ZD_TOOFAR))
		return 0;
	return best;
}

/* The raw DEFLATE stream of in[0..n) into w, its last byte padded with zero bits. */
static inline void mk_zd_deflate_(struct mk_zd_bitw_ *w, const unsigned char *in, size_t n, mk_zlib_work *k)
{
	struct mk_zd_block_ *b = &k->b;
	uint32_t *head = k->head, *prev = k->prev;
	size_t p = 0, start = 0, len = 0, dist = 0, next_len = 0, next_dist = 0;
	int have_next = 0;

	if (n >= UINT32_MAX - 1) {
		mk_zd_send_stored_(w, in, n, 1);
		return;
	}
	mk_zd_sym_tables_(k);
	w->lsym = k->lsym;
	w->dsym = k->dsym;
	memset(head, 0, sizeof k->head);
	memset(prev, 0, sizeof k->prev);
	b->n = 0;
	while (p < n) {
		if (have_next) {
			len = next_len;
			dist = next_dist;
			have_next = 0;
		} else {
			len = mk_zd_longest_(in, n, p, head, prev, &dist);
		}
		if (n - p >= 3) {
			uint32_t h = mk_zd_hash3_(in + p);

			prev[p & (MK_ZD_WSIZE - 1)] = head[h];
			head[h] = (uint32_t)(p + 1);
		}
#if defined(MK_MUTATE) && MK_MUTATE == 4075
		if (0) {
#else
		if (len && len < MK_ZD_LAZY && p + 1 < n) {
#endif
			next_len = mk_zd_longest_(in, n, p + 1, head, prev, &next_dist);
			have_next = 1;
			if (next_len > len)
				len = 0;
		}
		if (len) {
			size_t q;

			b->len[b->n] = (uint16_t)len;
			b->dist[b->n++] = (uint16_t)dist;
			for (q = p + 1; q < p + len; q++)
				if (n - q >= 3) {
					uint32_t h = mk_zd_hash3_(in + q);

					prev[q & (MK_ZD_WSIZE - 1)] = head[h];
					head[h] = (uint32_t)(q + 1);
				}
			p += len;
			have_next = 0;
		} else {
			b->len[b->n] = in[p];
			b->dist[b->n++] = 0;
			p++;
		}
		if (b->n == MK_ZD_BLOCK) {
			mk_zd_send_block_(w, b, in + start, p - start, p == n);
			start = p;
			b->n = 0;
			if (p == n)
				goto done;
		}
	}
	mk_zd_send_block_(w, b, in + start, p - start, 1);
done:
	if (w->n)
		mk_zd_put_(w, 0, 8 - w->n);
}

static inline void mk_zd_be32_(struct mk_zd_bitw_ *w, uint32_t v)
{
	unsigned char t[4] = { (unsigned char)(v >> 24), (unsigned char)(v >> 16), (unsigned char)(v >> 8), (unsigned char)v };

	mk_zd_add_(w, t, 4);
}

static inline void mk_zd_le32_(struct mk_zd_bitw_ *w, uint32_t v)
{
	unsigned char t[4] = { (unsigned char)v, (unsigned char)(v >> 8), (unsigned char)(v >> 16), (unsigned char)(v >> 24) };

	mk_zd_add_(w, t, 4);
}

/* The result of an encoding that began with out->len at start: on a refusal, out->len back at start. */
static inline int mk_zd_end_(struct mk_zd_bitw_ *w, size_t start)
{
	if (!w->err)
		return 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 4079)
	w->out->len = start;
#else
	(void)start;
#endif
	return MK_ZLIB_ROOM;
}

/* Room for the output of any encoding call on n bytes (at most 6 bytes a stored block and 6 a block of symbols, and
   the gzip wrapper's 18); 0 when that passes SIZE_MAX. */
static inline size_t mk_zlib_bound(size_t n)
{
#if defined(MK_MUTATE) && MK_MUTATE == 4078
	size_t extra = 6 * (n / 65535 + 3) + 18;
#else
	size_t extra = 6 * (n / 16384 + n / 65535 + 3) + 18;
#endif

	return n > SIZE_MAX - extra ? 0 : n + extra;
}

/* A zlib stream of stored blocks (no compression), which any zlib reader takes as any other stream. */
static inline int mk_zlib_store(mk_zlib_out *out, const void *data, size_t n)
{
	struct mk_zd_bitw_ w = { out, 0, 0, 0, NULL, NULL };
	const unsigned char *in = (const unsigned char *)data;
	size_t start = out->len;
	uint32_t ad = mk_zlib_adler32(in, n);

	mk_zd_addc_(&w, 0x78);
	mk_zd_addc_(&w, 0x01);
	do {
		size_t len = n < 65535 ? n : 65535;
		unsigned char h[5];

		h[0] = len == n;
		h[1] = (unsigned char)(len & 0xff);
		h[2] = (unsigned char)(len >> 8);
		h[3] = (unsigned char)(~len & 0xff);
		h[4] = (unsigned char)((~len >> 8) & 0xff);
		mk_zd_add_(&w, h, 5);
		mk_zd_add_(&w, in, len);
		in += len;
		n -= len;
	} while (n);
	mk_zd_be32_(&w, ad);
	return mk_zd_end_(&w, start);
}

/* A raw DEFLATE stream of in[0..n). */
static inline int mk_zlib_deflate(mk_zlib_out *out, const void *in, size_t n, mk_zlib_work *work)
{
	struct mk_zd_bitw_ w = { out, 0, 0, 0, NULL, NULL };
	size_t start = out->len;

	mk_zd_deflate_(&w, (const unsigned char *)in, n, work);
	return mk_zd_end_(&w, start);
}

/* A zlib stream of in[0..n). */
static inline int mk_zlib_compress(mk_zlib_out *out, const void *in, size_t n, mk_zlib_work *work)
{
	struct mk_zd_bitw_ w = { out, 0, 0, 0, NULL, NULL };
	size_t start = out->len;

	if (n >= UINT32_MAX - 1)
		return mk_zlib_store(out, in, n);
	mk_zd_addc_(&w, 0x78);
	mk_zd_addc_(&w, 0x9c);
	mk_zd_deflate_(&w, (const unsigned char *)in, n, work);
	mk_zd_be32_(&w, mk_zlib_adler32(in, n));
	return mk_zd_end_(&w, start);
}

/* A gzip member of in[0..n): no name, time 0, operating system unknown (255). */
static inline int mk_zlib_gzip(mk_zlib_out *out, const void *in, size_t n, mk_zlib_work *work)
{
	static const unsigned char head[10] = { 0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255 };
	struct mk_zd_bitw_ w = { out, 0, 0, 0, NULL, NULL };
	size_t start = out->len;

	mk_zd_add_(&w, head, sizeof head);
	mk_zd_deflate_(&w, (const unsigned char *)in, n, work);
	mk_zd_le32_(&w, mk_zlib_crc32(0, in, n));
#if defined(MK_MUTATE) && MK_MUTATE == 4080
	mk_zd_le32_(&w, (uint32_t)n + 1);
#else
	mk_zd_le32_(&w, (uint32_t)n);
#endif
	return mk_zd_end_(&w, start);
}
#endif
