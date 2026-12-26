"""Generate a tiny .S assembly wrapper embedding amr_ref.z via .incbin (ELF & Mach-O)."""
import os
import sys

src = os.path.abspath(sys.argv[1])
dst = sys.argv[2]
size = os.path.getsize(src)
esc = src.replace("\\", "\\\\").replace('"', '\\"')

asm = f"""#ifdef __APPLE__
    .section __TEXT,__const
    .p2align 3
l_lit_amr_ref_bytes:
    .incbin "{esc}"
    .section __DATA,__data
    .globl _lit_amr_ref_ptr
    .p2align 3
_lit_amr_ref_ptr:
    .quad l_lit_amr_ref_bytes
    .globl _lit_amr_ref_z_len
    .p2align 3
_lit_amr_ref_z_len:
    .quad {size}
.subsections_via_symbols
#else
    .section .rodata
    .p2align 3
.L_lit_amr_ref_bytes:
    .incbin "{esc}"
    .section .data.rel.ro,"aw",@progbits
    .globl lit_amr_ref_ptr
    .p2align 3
lit_amr_ref_ptr:
    .quad .L_lit_amr_ref_bytes
    .globl lit_amr_ref_z_len
    .p2align 3
lit_amr_ref_z_len:
    .quad {size}
    .section .note.GNU-stack,"",@progbits
#endif
"""
with open(dst, "w", encoding="ascii") as f:
    f.write(asm)
