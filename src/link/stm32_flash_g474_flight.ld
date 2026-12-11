/*
*****************************************************************************
**
**  File        : stm32_flash.ld
**
**  Abstract    : Linker script for STM32G474 (Category 3) device with
**                512KByte FLASH and 96KByte SRAM and 32KByte CCM SRAM
**                (flight image: RAM spills 6.5K into the CCM SRAM; the code of the position EKF at 0x10001A00,
**                vector table and stack at 0x2001F400)
**
*****************************************************************************
*/

/* Specify the memory areas. */
MEMORY
{
    FLASH (rx)        : ORIGIN = 0x08000000, LENGTH = 10K
    FLASH_CONFIG (r)  : ORIGIN = 0x08004000, LENGTH = 8K
    FLASH1 (rx)       : ORIGIN = 0x08006000, LENGTH = 496K

    SYSTEM_MEMORY (r) : ORIGIN = 0x1FFF0000, LENGTH = 64K
/* Below are the true lengths for normal and close coupled RAM
 *    RAM (xrw)         : ORIGIN = 0x20000000, LENGTH = 96K
 *    CCM (xrw)         : ORIGIN = 0x20018000, LENGTH = 32K
 * Flight image (no USE_HIL_SIH; the HIL image keeps stm32_flash_g474.ld): the normal RAM overflow occupies the first 6.5K of CCM
 * (0x20018000-0x20019A00), the next 22.5K are the I-bus
 * alias of the CCM SRAM (0x10001A00-0x10007400) for code that is copied there at startup (.ccm_code, EKF_FAST_CODE),
 * and 3K at the end keep the vector table, the stack and fastram. CCM is aligned to a 512 byte boundary
 */
    RAM (xrw)         : ORIGIN = 0x20000000, LENGTH = 102K + 512
    CCM_CODE (rx)     : ORIGIN = 0x10001A00, LENGTH = 22K + 512
    CCM (xrw)         : ORIGIN = 0x2001F400, LENGTH = 3K
    MEMORY_B1 (rx)    : ORIGIN = 0x60000000, LENGTH = 0K
}

REGION_ALIAS("STACKRAM", CCM)
REGION_ALIAS("FASTRAM", CCM)
REGION_ALIAS("VECTAB", CCM)

/* Put various bits and bobs of data into the free space after the vector table in sector 0 to save flash space. */

REGION_ALIAS("MOVABLE_FLASH", FLASH)

INCLUDE "stm32_flash_g4_split.ld"
