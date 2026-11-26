#include <encoded_sizes.h>
#include <string.h>
#include <verification.h>

int
main(void)
{
    unsigned char public_key[PUBLICKEY_BYTES] = { 0 };
    unsigned char signature[SIGNATURE_BYTES] = { 0 };
    public_key_t decoded_public_key = { 0 };
    signature_t decoded_signature;

    if (public_key_from_bytes(&decoded_public_key, public_key) !=
        public_key + PUBLICKEY_BYTES) {
        return 1;
    }
    if (!signature_from_bytes(&decoded_signature, signature)) {
        return 1;
    }

    /* Length bytes are attacker controlled.  Reject them before any shift or
     * isogeny computation, including the former UINT8_MAX shift/DoS case. */
    decoded_signature.backtracking = UINT16_MAX;
    if (protocols_verify(&decoded_signature, &decoded_public_key, NULL, 0)) {
        return 1;
    }
    decoded_signature.backtracking = 0;
    decoded_signature.two_resp_length = UINT16_MAX;
    if (protocols_verify(&decoded_signature, &decoded_public_key, NULL, 0)) {
        return 1;
    }

    memset(signature + FP2_ENCODED_BYTES, 0xff, RESPONSE_EXPONENT_BYTES);
    if (signature_from_bytes(&decoded_signature, signature))
        return 1;
    memset(signature + FP2_ENCODED_BYTES, 0, 2 * RESPONSE_EXPONENT_BYTES);
    signature[FP2_ENCODED_BYTES] = (unsigned char)SQIsign_response_length;
    signature[FP2_ENCODED_BYTES + RESPONSE_EXPONENT_BYTES] = 1;
#if RESPONSE_EXPONENT_BYTES == 2
    signature[FP2_ENCODED_BYTES + 1] = SQIsign_response_length >> 8;
#endif
    if (signature_from_bytes(&decoded_signature, signature))
        return 1;

#if RESPONSE_EXPONENT_BYTES == 2
    const uint16_t boundaries[] = {255, 256, SQIsign_response_length};
    for (unsigned i = 0; i < sizeof(boundaries) / sizeof(*boundaries); ++i) {
        signature_t encoded = { 0 };
        encoded.backtracking = boundaries[i];
        encoded.two_resp_length = SQIsign_response_length - boundaries[i];
        signature_to_bytes(signature, &encoded);
        if (!signature_from_bytes(&decoded_signature, signature) ||
            decoded_signature.backtracking != encoded.backtracking ||
            decoded_signature.two_resp_length != encoded.two_resp_length ||
            signature[FP2_ENCODED_BYTES] != (unsigned char)boundaries[i] ||
            signature[FP2_ENCODED_BYTES + 1] != (boundaries[i] >> 8))
            return 1;
    }
#endif

    memset(public_key, 0xff, FP2_ENCODED_BYTES);
    if (public_key_from_bytes(&decoded_public_key, public_key) != NULL) {
        return 1;
    }

    memset(signature, 0xff, FP2_ENCODED_BYTES);
    if (signature_from_bytes(&decoded_signature, signature)) {
        return 1;
    }

    return 0;
}
