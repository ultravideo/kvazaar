/*****************************************************************************
 * This file is part of Kvazaar HEVC encoder.
 *
 * Copyright (c) 2021, Tampere University, ITU/ISO/IEC, project contributors
 * All rights reserved.
 * 
 * Redistribution and use in source and binary forms, with or without modification,
 * are permitted provided that the following conditions are met:
 * 
 * * Redistributions of source code must retain the above copyright notice, this
 *   list of conditions and the following disclaimer.
 * 
 * * Redistributions in binary form must reproduce the above copyright notice, this
 *   list of conditions and the following disclaimer in the documentation and/or
 *   other materials provided with the distribution.
 * 
 * * Neither the name of the Tampere University or ITU/ISO/IEC nor the names of its
 *   contributors may be used to endorse or promote products derived from
 *   this software without specific prior written permission.
 * 
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
 * ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION HOWEVER CAUSED AND ON
 * ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 * INCLUDING NEGLIGENCE OR OTHERWISE ARISING IN ANY WAY OUT OF THE USE OF THIS
 ****************************************************************************/

#include "kvazaar.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bitstream.h"
#include "cfg.h"
#include "checkpoint.h"
#include "encoder.h"
#include "encoder_state-bitstream.h"
#include "encoder_state-ctors_dtors.h"
#include "encoderstate.h"
#include "global.h"
#include "image.h"
#include "input_frame_buffer.h"
#include "kvazaar_internal.h"
#include "strategyselector.h"
#include "threadqueue.h"
#include "videoframe.h"
#include "rate_control.h"
#include "lookahead.h"


static void kvazaar_close(kvz_encoder *encoder)
{
  if (encoder) {
    // The threadqueue must be stopped before freeing states.
    if (encoder->control) {
      kvz_threadqueue_stop(encoder->control->threadqueue);
    }

    if (encoder->states) {
      // Flush input frame buffer.
      kvz_picture *pic = NULL;
      while ((pic = kvz_encoder_feed_frame(&encoder->input_buffer,
                                           &encoder->states[0],
                                           NULL,
                                           1)) != NULL) {
        kvz_image_free(pic);
        pic = NULL;
      }

      for (unsigned i = 0; i < encoder->num_encoder_states; ++i) {
        kvz_encoder_state_finalize(&encoder->states[i]);
      }
    }
    FREE_POINTER(encoder->states);

    // Discard const from the pointer.
    kvz_encoder_control_free((void*) encoder->control);
    encoder->control = NULL;
  }
  FREE_POINTER(encoder);
}


static kvz_encoder * kvazaar_open(const kvz_config *cfg)
{
  kvz_encoder *encoder = NULL;

  //Initialize strategies
  // TODO: Make strategies non-global
  if (!kvz_strategyselector_init(cfg->cpuid, KVZ_BIT_DEPTH, cfg->enable_logging_output)) {
    fprintf(stderr, "Failed to initialize strategies.\n");
    goto kvazaar_open_failure;
  }

  encoder = calloc(1, sizeof(kvz_encoder));
  if (!encoder) {
    goto kvazaar_open_failure;
  }

  encoder->control = kvz_encoder_control_init(cfg);
  if (!encoder->control) {
    goto kvazaar_open_failure;
  }

  encoder->num_encoder_states = encoder->control->cfg.owf + 1;
  encoder->cur_state_num = 0;
  encoder->out_state_num = 0;
  encoder->frames_started = 0;
  encoder->frames_done = 0;

  kvz_init_input_frame_buffer(&encoder->input_buffer);

  encoder->states = calloc(encoder->num_encoder_states, sizeof(encoder_state_t));
  if (!encoder->states) {
    goto kvazaar_open_failure;
  }

  for (unsigned i = 0; i < encoder->num_encoder_states; ++i) {
    encoder->states[i].encoder_control = encoder->control;
    if (!kvz_encoder_state_init(&encoder->states[i], NULL)) {
      goto kvazaar_open_failure;
    }

    encoder->states[i].frame->QP = (int8_t)cfg->qp;
  }

  for (int i = 0; i < encoder->num_encoder_states; ++i) {
    if (i == 0) {
      encoder->states[i].previous_encoder_state = &encoder->states[encoder->num_encoder_states - 1];
    } else {
      encoder->states[i].previous_encoder_state = &encoder->states[(i - 1) % encoder->num_encoder_states];
    }
    kvz_encoder_state_match_children_of_previous_frame(&encoder->states[i]);
  }

  encoder->states[encoder->cur_state_num].frame->num = -1;

  return encoder;

kvazaar_open_failure:
  kvazaar_close(encoder);
  return NULL;
}


static void set_frame_info(kvz_frame_info *const info, const encoder_state_t *const state)
{
  info->poc = state->frame->poc,
  info->qp = state->frame->QP;
  info->nal_unit_type = state->frame->pictype;
  info->slice_type = state->frame->slicetype;

  memset(info->ref_list[0], 0, 16 * sizeof(int));
  memset(info->ref_list[1], 0, 16 * sizeof(int));

  for (size_t i = 0; i < state->frame->ref_LX_size[0]; i++) {
    info->ref_list[0][i] = state->frame->ref->pocs[state->frame->ref_LX[0][i]];
  }

  for (size_t i = 0; i < state->frame->ref_LX_size[1]; i++) {
    info->ref_list[1][i] = state->frame->ref->pocs[state->frame->ref_LX[1][i]];
  }

  info->ref_list_len[0] = state->frame->ref_LX_size[0];
  info->ref_list_len[1] = state->frame->ref_LX_size[1];
}


static int kvazaar_headers(kvz_encoder *enc,
                           kvz_data_chunk **data_out,
                           uint32_t *len_out)
{
  if (data_out) *data_out = NULL;
  if (len_out) *len_out = 0;

  bitstream_t stream;
  kvz_bitstream_init(&stream);

  kvz_encoder_state_write_parameter_sets(&stream, &enc->states[enc->cur_state_num]);

  // Get stream length before taking chunks since that clears the stream.
  if (len_out) *len_out = kvz_bitstream_tell(&stream) / 8;
  if (data_out) *data_out = kvz_bitstream_take_chunks(&stream);

  kvz_bitstream_finalize(&stream);
  return 1;
}


/**
* \brief Separate a single field from a frame.
*
* \param frame_in           input frame to extract field from
* \param source_scan_type   scan type of input material (0: progressive, 1:top field first, 2:bottom field first)
* \param field parity   
* \param field_out
*
* \return              1 on success, 0 on failure
*/
static int yuv_io_extract_field(const kvz_picture *frame_in, unsigned source_scan_type, unsigned field_parity, kvz_picture *field_out)
{
  if ((source_scan_type != 1) && (source_scan_type != 2)) return 0;
  if ((field_parity != 0)     && (field_parity != 1))     return 0;

  unsigned offset = 0;
  if (source_scan_type == 1) offset = field_parity ? 1 : 0;
  else if (source_scan_type == 2) offset = field_parity ? 0 : 1;  

  //Luma
  for (int i = 0; i < field_out->height; ++i){
    kvz_pixel *row_in  = frame_in->y + MIN(frame_in->height - 1, 2 * i + offset) * frame_in->stride;
    kvz_pixel *row_out = field_out->y + i * field_out->stride;
    memcpy(row_out, row_in, sizeof(kvz_pixel) * frame_in->width);
  }

  const uint8_t chroma_shift_w = (field_out->chroma_format == 0 || field_out->chroma_format == 3) ? 0 : 1;
  const uint8_t chroma_shift_h = (field_out->chroma_format == 1) ? 1 : 0;

  //Chroma
  for (int i = 0; i < field_out->height >> chroma_shift_h; ++i){
    kvz_pixel *row_in = frame_in->u + MIN((frame_in->height >> chroma_shift_h) - 1, 2 * i + offset) * (frame_in->stride >> chroma_shift_w);
    kvz_pixel *row_out = field_out->u + i * (field_out->stride >> chroma_shift_w);
    memcpy(row_out, row_in, sizeof(kvz_pixel) * (frame_in->width >> chroma_shift_w));
  }

  for (int i = 0; i < field_out->height >> chroma_shift_h; ++i){
    kvz_pixel *row_in = frame_in->v + MIN((frame_in->height >> chroma_shift_h) - 1, 2 * i + offset) * (frame_in->stride >> chroma_shift_w);
    kvz_pixel *row_out = field_out->v + i * (field_out->stride >> chroma_shift_w);
    memcpy(row_out, row_in, sizeof(kvz_pixel) * (frame_in->width >> chroma_shift_w));
  }

  return 1;
}


/**
 * \brief Feed a picture to the encoder and collect a finished picture.
 *
 * \param pic_in  picture to add to the input buffer or NULL
 * \param eos     when pic_in is NULL: signal the end of the input to the
 *                input buffer so that the remaining pictures are released
 * \param flush   wait for the next picture to be finished if any pictures
 *                are being encoded
 */
static int encode_internal(kvz_encoder *enc,
                           kvz_picture *pic_in,
                           bool eos,
                           bool flush,
                           kvz_data_chunk **data_out,
                           uint32_t *len_out,
                           kvz_picture **pic_out,
                           kvz_picture **src_out,
                           kvz_frame_info *info_out)
{
  if (data_out) *data_out = NULL;
  if (len_out) *len_out = 0;
  if (pic_out) *pic_out = NULL;
  if (src_out) *src_out = NULL;

  encoder_state_t *state = &enc->states[enc->cur_state_num];

  if (!state->frame->prepared) {
    kvz_encoder_prepare(state);
  }

  if (pic_in != NULL) {
    // FIXME: The frame number printed here is wrong when GOP is enabled.
    CHECKPOINT_MARK("read source frame: %d", state->frame->num + enc->control->cfg.seek);
  }

  kvz_picture* frame = NULL;
  if (pic_in != NULL || eos) {
    frame = kvz_encoder_feed_frame(
      &enc->input_buffer, state, pic_in,
      enc->frames_done || state->encoder_control->cfg.rc_algorithm != KVZ_OBA
    );
  }
  if (frame) {
    assert(state->frame->num == enc->frames_started);

    // Start encoding.
    kvz_encode_one_frame(state, frame);
    enc->frames_started += 1;
  }

  // If we have finished encoding as many frames as we have started, we are done.
  if (enc->frames_done == enc->frames_started) {
    return 1;
  }

  if (!state->frame->done) {
    // We started encoding a frame; move to the next encoder state.
    enc->cur_state_num = (enc->cur_state_num + 1) % (enc->num_encoder_states);
  }

  encoder_state_t *output_state = &enc->states[enc->out_state_num];
  if ((!output_state->frame->done &&
       (flush || enc->cur_state_num == enc->out_state_num)) ||
       (state->frame->num == 0  && state->encoder_control->cfg.rc_algorithm == KVZ_OBA)) {

    kvz_threadqueue_waitfor(enc->control->threadqueue, output_state->tqj_bitstream_written);
    // The job pointer must be set to NULL here since it won't be usable after
    // the next frame is done.
    kvz_threadqueue_free_job(&output_state->tqj_bitstream_written);

    if (output_state->frame->encoding_failed) {
      // The bitstream of the frame is invalid. Discard it and fail this and
      // all further calls.
      kvz_bitstream_free_chunks(kvz_bitstream_take_chunks(&output_state->stream));
      output_state->frame->done = 1;
      output_state->frame->prepared = 0;
      enc->frames_done += 1;
      enc->out_state_num = (enc->out_state_num + 1) % (enc->num_encoder_states);
      enc->failed = true;
      fprintf(stderr, "Encoding the picture with POC %d failed.\n",
              output_state->frame->poc);
      return 0;
    }

    // Get stream length before taking chunks since that clears the stream.
    if (len_out) *len_out = kvz_bitstream_tell(&output_state->stream) / 8;
    if (data_out) *data_out = kvz_bitstream_take_chunks(&output_state->stream);
    if (pic_out) *pic_out = kvz_image_copy_ref(output_state->tile->frame->rec);
    if (src_out) {
      // With the temporal filter the original picture is output instead of
      // the filtered one that was coded.
      const kvz_la_result *la = output_state->frame->la;
      kvz_picture *src = (la && la->orig) ? la->orig : output_state->tile->frame->source;
      *src_out = kvz_image_copy_ref(src);
    }
    if (info_out) set_frame_info(info_out, output_state);

    output_state->frame->done = 1;
    output_state->frame->prepared = 0;
    enc->frames_done += 1;

    enc->out_state_num = (enc->out_state_num + 1) % (enc->num_encoder_states);
  }

  return 1;
}


/**
 * \brief Encode with the lookahead in front of the input buffer.
 *
 * Input pictures are first queued in the lookahead. A picture is released to
 * the input buffer when the lookahead is full, or when flushing. Before a
 * picture that starts a new scene is released, the input buffer is drained
 * so that the scene starts a new coded video sequence with an IDR picture.
 *
 * As with the plain encoder, at most one picture is output per call and,
 * when pic_in is NULL, a picture is output as long as any remain.
 */
static int encode_with_lookahead(kvz_encoder *enc,
                                 kvz_picture *pic_in,
                                 kvz_data_chunk **data_out,
                                 uint32_t *len_out,
                                 kvz_picture **pic_out,
                                 kvz_picture **src_out,
                                 kvz_frame_info *info_out)
{
  kvz_lookahead *la = enc->control->lookahead;
  const bool flush = pic_in == NULL;

  if (data_out) *data_out = NULL;
  if (len_out) *len_out = 0;
  if (pic_out) *pic_out = NULL;
  if (src_out) *src_out = NULL;

  if (pic_in) {
    kvz_lookahead_push(la, pic_in);
  }

#define GOT_OUTPUT() ((len_out && *len_out > 0) || (data_out && *data_out) || \
                      (pic_out && *pic_out) || (src_out && *src_out))

  for (;;) {
    if (enc->scenecut_pending) {
      // Drain the input buffer before starting the new scene.
      if (kvz_input_frame_buffer_pending(&enc->input_buffer)) {
        if (!encode_internal(enc, NULL, true, flush, data_out, len_out, pic_out, src_out, info_out)) {
          return 0;
        }
        if (GOT_OUTPUT()) return 1;
        continue;
      }
      kvz_input_frame_buffer_restart(&enc->input_buffer);
      enc->scenecut_pending = false;
      enc->scenecut_ready = true;
    }

    if (kvz_lookahead_ready(la, flush)) {
      if (!enc->scenecut_ready && kvz_lookahead_next_is_scenecut(la) &&
          enc->input_buffer.num_in > 0) {
        enc->scenecut_pending = true;
        continue;
      }
      enc->scenecut_ready = false;

      kvz_picture *frame = kvz_lookahead_pop(la);
      const int ok = encode_internal(enc, frame, false, flush, data_out, len_out, pic_out, src_out, info_out);
      kvz_image_free(frame);
      if (!ok) return 0;
      if (GOT_OUTPUT()) return 1;
      continue;
    }

    if (flush) {
      // The lookahead is empty, release the rest of the input buffer.
      return encode_internal(enc, NULL, true, true, data_out, len_out, pic_out, src_out, info_out);
    }
    return 1;
  }
#undef GOT_OUTPUT
}


static int kvazaar_encode(kvz_encoder *enc,
                          kvz_picture *pic_in,
                          kvz_data_chunk **data_out,
                          uint32_t *len_out,
                          kvz_picture **pic_out,
                          kvz_picture **src_out,
                          kvz_frame_info *info_out)
{
  if (enc->failed) {
    if (data_out) *data_out = NULL;
    if (len_out) *len_out = 0;
    if (pic_out) *pic_out = NULL;
    if (src_out) *src_out = NULL;
    return 0;
  }

  if (enc->control->lookahead) {
    return encode_with_lookahead(enc, pic_in, data_out, len_out, pic_out, src_out, info_out);
  }
  return encode_internal(enc, pic_in, pic_in == NULL, pic_in == NULL,
                         data_out, len_out, pic_out, src_out, info_out);
}


static int kvazaar_field_encoding_adapter(kvz_encoder *enc,
                                          kvz_picture *pic_in,
                                          kvz_data_chunk **data_out,
                                          uint32_t *len_out,
                                          kvz_picture **pic_out,
                                          kvz_picture **src_out,
                                          kvz_frame_info *info_out)
{
  if (enc->control->cfg.source_scan_type == KVZ_INTERLACING_NONE) {
    // For progressive, simply call the normal encoding function.
    return kvazaar_encode(enc, pic_in, data_out, len_out, pic_out, src_out, info_out);
  }

  // For interlaced, make two fields out of the input frame and call encode on them separately.
  // NOTE: color mode changes not tested for interlaced
  encoder_state_t *state = &enc->states[enc->cur_state_num];
  kvz_picture *first_field = NULL, *second_field = NULL;
  struct {
    kvz_data_chunk* data_out;
    uint32_t len_out;
  } first = { 0, 0 }, second = { 0, 0 };

  if (pic_out) *pic_out = NULL;

  if (pic_in != NULL) {
    first_field = kvz_image_alloc(state->encoder_control->cfg.chroma_format, state->encoder_control->in.width, state->encoder_control->in.height);
    if (first_field == NULL) {
      goto kvazaar_field_encoding_adapter_failure;
    }
    second_field = kvz_image_alloc(state->encoder_control->cfg.chroma_format, state->encoder_control->in.width, state->encoder_control->in.height);
    if (second_field == NULL) {
      goto kvazaar_field_encoding_adapter_failure;
    }

    yuv_io_extract_field(pic_in, pic_in->interlacing, 0, first_field);
    yuv_io_extract_field(pic_in, pic_in->interlacing, 1, second_field);
    
    first_field->pts = pic_in->pts;
    first_field->dts = pic_in->dts;
    first_field->interlacing = pic_in->interlacing;

    // Should the second field have higher pts and dts? It shouldn't affect anything.
    second_field->pts = pic_in->pts;
    second_field->dts = pic_in->dts;
    second_field->interlacing = pic_in->interlacing;
  }

  if (!kvazaar_encode(enc, first_field, &first.data_out, &first.len_out, pic_out, NULL, info_out)) {
    goto kvazaar_field_encoding_adapter_failure;
  }
  if (!kvazaar_encode(enc, second_field, &second.data_out, &second.len_out, NULL, NULL, NULL)) {
    goto kvazaar_field_encoding_adapter_failure;
  }

  kvz_image_free(first_field);
  kvz_image_free(second_field);

  // Concatenate bitstreams.
  if (len_out != NULL) {
    *len_out = first.len_out + second.len_out;
  }
  if (data_out != NULL) {
    *data_out = first.data_out;
    if (first.data_out != NULL) {
      kvz_data_chunk *chunk = first.data_out;
      while (chunk->next != NULL) {
        chunk = chunk->next;
      }
      chunk->next = second.data_out;
    }
  }

  if (src_out != NULL) {
    // TODO: deinterlace the fields to one picture.
  }

  return 1;

kvazaar_field_encoding_adapter_failure:
  kvz_image_free(first_field);
  kvz_image_free(second_field);
  kvz_bitstream_free_chunks(first.data_out);
  kvz_bitstream_free_chunks(second.data_out);
  if (pic_out) {
    // Set by the first field when encoding the second field failed.
    kvz_image_free(*pic_out);
    *pic_out = NULL;
  }
  return 0;
}


//! The API for the bit depth that this file is compiled with (KVZ_BIT_DEPTH).
static const kvz_api kvz_api_impl = {
  .config_alloc = kvz_config_alloc,
  .config_init = kvz_config_init,
  .config_destroy = kvz_config_destroy,
  .config_parse = kvz_config_parse,

  .picture_alloc = kvz_image_alloc_420,
  .picture_free = kvz_image_free,

  .chunk_free = kvz_bitstream_free_chunks,

  .encoder_open = kvazaar_open,
  .encoder_close = kvazaar_close,
  .encoder_headers = kvazaar_headers,
  .encoder_encode = kvazaar_field_encoding_adapter,

  .picture_alloc_csp = kvz_image_alloc,
};

// The kvz_api_get functions of the additional bit depths compiled into the
// same library, renamed by multilib_rename.h.
#ifdef KVZ_MULTILIB_10BIT
const kvz_api * kvz_api_get_10bit(int bit_depth);
#endif
#ifdef KVZ_MULTILIB_12BIT
const kvz_api * kvz_api_get_12bit(int bit_depth);
#endif


const kvz_api * kvz_api_get(int bit_depth)
{
  if (bit_depth == KVZ_BIT_DEPTH) {
    return &kvz_api_impl;
  }
#ifdef KVZ_MULTILIB_10BIT
  if (bit_depth == 10) {
    return kvz_api_get_10bit(bit_depth);
  }
#endif
#ifdef KVZ_MULTILIB_12BIT
  if (bit_depth == 12) {
    return kvz_api_get_12bit(bit_depth);
  }
#endif
  return NULL;
}


const char * kvz_get_version_string()
{
    return VERSION_STRING;
}


int kvz_get_version_major()
{
    return KVZ_VERSION_MAJOR;
}


int kvz_get_version_minor()
{
    return KVZ_VERSION_MINOR;
}


int kvz_get_version_revision()
{
    return KVZ_VERSION_REVISION;
}


const char * kvz_get_compiler_string()
{
    return KVZ_COMPILER_STRING;
}


const char * kvz_get_compile_date_string()
{
    return KVZ_COMPILE_DATE;
}
