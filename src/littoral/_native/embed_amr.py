"""Generate a tiny .S assembly wrapper embedding amr_ref.z via .incbin (ELF & Mach-O)."""
import os
import sys

src = os.path.abspath(sys.argv[1])
dst = sys.argv[2]
size = os.path.getsize(src)
esc = src.replace("\\", "\\\\").replace('"', '\\"')

asm = f"""#ifdef __APPLE__
    .section __TEXT,__const
    .globl _lit_amr_ref_z
    .globl _lit_amr_ref_z_len
    .p2align 3
_lit_amr_ref_z:
    .incbin "{esc}"
    .p2align 3
_lit_amr_ref_z_len:
    .quad {size}
#else
    .section .rodata
    .globl lit_amr_ref_z
    .globl lit_amr_ref_z_len
    .p2align 3
lit_amr_ref_z:
    .incbin "{esc}"
    .p2align 3
lit_amr_ref_z_len:
    .quad {size}
    .section .note.GNU-stack,"",@progbits
#endif
"""
with open(dst, "w", encoding="ascii") as f:
    f.write(asm)
