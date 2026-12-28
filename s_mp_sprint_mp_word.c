#include "tommath_private.h"
#ifdef S_MP_SPRINT_MP_WORD_C
/* LibTomMath, multiple-precision integer library -- Tom St Denis */
/* SPDX-License-Identifier: Unlicense */

/* TODO: maek file and put in tommath_private.h */
static void s_reverse(char *s, size_t len)
{
   size_t ix = 0, iy = len - 1u;
   while (ix < iy) {
      MP_EXCH(char, s[ix], s[iy]);
      ++ix;
      --iy;
   }
}

/* Set paramter buf = NULL to just count */
static int print_mp_word(mp_word n, int base, char *buf)
{
   const char alphabet[] = "0123456789abcdef";
   /* Shouldn't that be ssize_t? */
   size_t string_length = 0;
   char *s, *sp;
   char str[40] = {0};

if(buf == NULL) {
   s = str;
   sp = str;
} else {
   s = buf;
   sp = buf;
}

   if ((base < 2) || (base > 16)) {
      return -1;
   }

   while (n != 0) {
      *sp = alphabet[n % base];
      sp++;
      n /= base;
      string_length++;
   }

   s_reverse(s, string_length);
   *sp = '\0';
   return string_length;
}



int s_mp_sprint_mp_word(mp_word a, size_t maxlen, unsigned int flags, int radix, char **formatted)
{
   char *buf, *cbuf;
   mp_err err = MP_OKAY;
   size_t size, written, mlen, extra = 0;
   int r = 0, i;
   bool prefix = false, forced_sign = false, space_sign = false, left_justify = false, zero_pad = false;


   if (flags & FLAG_FORCE_SIGN) {
      forced_sign = true;
      extra++;
   }
   if (flags & FLAG_SPACE_SIGN) {
      space_sign = true;
      extra++;
   }
   if (flags & FLAG_HASH) {
      prefix = true;
      extra +=2;
   }
   if (flags & FLAG_LEFT_JUSTIFY) {
      left_justify = true;
   }
   if (flags & FLAG_ZERO_PAD) {
      zero_pad = true;
   }

   /* We need the exact value here. */
   size = print_mp_word(a, radix, NULL);
   if (maxlen > 0) {
      mlen = maxlen;
   } else {
      mlen = size;
   }

   /* We have the exact number of digits and the limit "mlen",
      we can measure the padding needed and allocate accordingly */
   if ((mlen > size) && (left_justify || zero_pad)) {
      /* we need padding for the difference between  mlen and size */
      extra += mlen - size;
   }

   buf = (char *) MP_MALLOC(size + extra);
   if (buf == NULL) {
      return MP_MEM;
   }
   /* Why put it in the buffer instead of just printing it? For the s(n)printf() coming next */
   cbuf = buf;

   /* Padding with spaces comes first */
   if (left_justify) {
      for (i = 0; i< (int)(mlen - size); i++) {
         *buf = (char) ' ';
         buf++;
         r++;
      }
   }
   if (space_sign) {
      *buf = (char) ' ';
      buf++;
      r++;
   }
   if (forced_sign) {
      *buf = (char) '+';
      buf++;
      r++;
   }
   /* Is there a prefix for base64? Would it be useful to invent one?
     (I like "@", it's ASCII and distinct) */
   if (prefix) {
      switch (radix) {
      case 2 :
         *buf = (char) '0';
         buf++;
         r++;
         *buf = (char) 'b';
         buf++;
         r++;
         break;
      case 8 :
         *buf = (char) '0';
         buf++;
         r++;
         break;
      case 16:
         *buf = (char) '0';
         buf++;
         r++;
         *buf = (char) 'x';
         buf++;
         r++;
         break;
      }
   }
   /* Padding with zeros comes after the prefix */
   if (zero_pad) {
      for (i = 0; i< (int)(mlen - size); i++) {
         *buf = (char) '0';
         buf++;
         r++;
      }
   }
   *buf = (char) '\0';

   written = print_mp_word(a, radix, buf);
   *formatted = cbuf;
   if (err != MP_OKAY) {
      return -1;
   } else {
      if ((maxlen > 0) && (maxlen < written)) {
         r += (int)maxlen;
      } else {
         r += (int)written;
      }
   }
   return r;
}



#endif
