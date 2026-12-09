CFLAGS ?= -O2

INCLUDES = -Ibasic_op -Iinclude_fx -Ilib_amr_fx
CODEC_FLAGS = -std=c17 -fwrapv
BUILD_DIR = .build

COMMON_SOURCES := $(wildcard basic_op/*.c common_fx/*.c lib_amr_fx/*.c)
DECODER_SOURCES := $(wildcard decoder_fx/*.c stereo_fx_eks/*.c)
ENCODER_SOURCES := $(wildcard encoder_fx/*.c)
OBJECTS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(COMMON_SOURCES) $(DECODER_SOURCES) $(ENCODER_SOURCES))

.PHONY: all clean
all: decoder-fx encoder-fx

decoder-fx: $(patsubst %.c,$(BUILD_DIR)/%.o,$(COMMON_SOURCES) $(DECODER_SOURCES))
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

encoder-fx: $(patsubst %.c,$(BUILD_DIR)/%.o,$(COMMON_SOURCES) $(ENCODER_SOURCES))
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD_DIR)/%.o: %.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CODEC_FLAGS) $(CFLAGS) -MMD -MP -c -o $@ $<

-include $(OBJECTS:.o=.d)

clean:
	$(RM) -r $(BUILD_DIR) decoder-fx encoder-fx
