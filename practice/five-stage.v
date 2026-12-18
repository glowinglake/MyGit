//=============================================================================
// 5-Stage Pipelined RISC CPU
// Stages: IF (Instruction Fetch) -> ID (Decode) -> EX (Execute) -> 
//         MEM (Memory Access) -> WB (Write Back)
//=============================================================================

`timescale 1ns / 1ps

//=============================================================================
// Top-Level CPU Module
//=============================================================================
module cpu_pipeline (
    input  wire        clk,
    input  wire        rst_n,
    output wire [31:0] debug_pc,
    output wire [31:0] debug_instr
);

    //-------------------------------------------------------------------------
    // Pipeline Control Signals
    //-------------------------------------------------------------------------
    wire        stall;
    wire        flush;
    wire [1:0]  forward_a;
    wire [1:0]  forward_b;
    
    //-------------------------------------------------------------------------
    // IF Stage Signals
    //-------------------------------------------------------------------------
    wire [31:0] if_pc;
    wire [31:0] if_pc_next;
    wire [31:0] if_instr;
    
    //-------------------------------------------------------------------------
    // IF/ID Pipeline Register Outputs
    //-------------------------------------------------------------------------
    wire [31:0] id_pc;
    wire [31:0] id_instr;
    
    //-------------------------------------------------------------------------
    // ID Stage Signals
    //-------------------------------------------------------------------------
    wire [4:0]  id_rs1;
    wire [4:0]  id_rs2;
    wire [4:0]  id_rd;
    wire [31:0] id_rs1_data;
    wire [31:0] id_rs2_data;
    wire [31:0] id_imm;
    wire [3:0]  id_alu_op;
    wire        id_alu_src;
    wire        id_mem_read;
    wire        id_mem_write;
    wire        id_reg_write;
    wire        id_mem_to_reg;
    wire        id_branch;
    wire        id_jump;
    
    //-------------------------------------------------------------------------
    // ID/EX Pipeline Register Outputs
    //-------------------------------------------------------------------------
    wire [31:0] ex_pc;
    wire [31:0] ex_rs1_data;
    wire [31:0] ex_rs2_data;
    wire [31:0] ex_imm;
    wire [4:0]  ex_rs1;
    wire [4:0]  ex_rs2;
    wire [4:0]  ex_rd;
    wire [3:0]  ex_alu_op;
    wire        ex_alu_src;
    wire        ex_mem_read;
    wire        ex_mem_write;
    wire        ex_reg_write;
    wire        ex_mem_to_reg;
    wire        ex_branch;
    wire        ex_jump;
    
    //-------------------------------------------------------------------------
    // EX Stage Signals
    //-------------------------------------------------------------------------
    wire [31:0] ex_alu_result;
    wire        ex_zero;
    wire [31:0] ex_branch_target;
    wire        ex_branch_taken;
    
    //-------------------------------------------------------------------------
    // EX/MEM Pipeline Register Outputs
    //-------------------------------------------------------------------------
    wire [31:0] mem_pc;
    wire [31:0] mem_alu_result;
    wire [31:0] mem_rs2_data;
    wire [4:0]  mem_rd;
    wire        mem_mem_read;
    wire        mem_mem_write;
    wire        mem_reg_write;
    wire        mem_mem_to_reg;
    wire        mem_branch_taken;
    wire [31:0] mem_branch_target;
    
    //-------------------------------------------------------------------------
    // MEM Stage Signals
    //-------------------------------------------------------------------------
    wire [31:0] mem_read_data;
    
    //-------------------------------------------------------------------------
    // MEM/WB Pipeline Register Outputs
    //-------------------------------------------------------------------------
    wire [31:0] wb_alu_result;
    wire [31:0] wb_mem_data;
    wire [4:0]  wb_rd;
    wire        wb_reg_write;
    wire        wb_mem_to_reg;
    
    //-------------------------------------------------------------------------
    // WB Stage Signals
    //-------------------------------------------------------------------------
    wire [31:0] wb_write_data;

    //=========================================================================
    // Stage 1: Instruction Fetch (IF)
    //=========================================================================
    instruction_fetch if_stage (
        .clk            (clk),
        .rst_n          (rst_n),
        .stall          (stall),
        .branch_taken   (mem_branch_taken),
        .branch_target  (mem_branch_target),
        .pc             (if_pc),
        .pc_next        (if_pc_next),
        .instr          (if_instr)
    );
    
    //=========================================================================
    // IF/ID Pipeline Register
    //=========================================================================
    pipe_reg_if_id if_id_reg (
        .clk            (clk),
        .rst_n          (rst_n),
        .stall          (stall),
        .flush          (flush | mem_branch_taken),
        .if_pc          (if_pc),
        .if_instr       (if_instr),
        .id_pc          (id_pc),
        .id_instr       (id_instr)
    );

    //=========================================================================
    // Stage 2: Instruction Decode (ID)
    //=========================================================================
    instruction_decode id_stage (
        .clk            (clk),
        .rst_n          (rst_n),
        .instr          (id_instr),
        .wb_rd          (wb_rd),
        .wb_write_data  (wb_write_data),
        .wb_reg_write   (wb_reg_write),
        .rs1            (id_rs1),
        .rs2            (id_rs2),
        .rd             (id_rd),
        .rs1_data       (id_rs1_data),
        .rs2_data       (id_rs2_data),
        .imm            (id_imm),
        .alu_op         (id_alu_op),
        .alu_src        (id_alu_src),
        .mem_read       (id_mem_read),
        .mem_write      (id_mem_write),
        .reg_write      (id_reg_write),
        .mem_to_reg     (id_mem_to_reg),
        .branch         (id_branch),
        .jump           (id_jump)
    );
    
    //=========================================================================
    // ID/EX Pipeline Register
    //=========================================================================
    pipe_reg_id_ex id_ex_reg (
        .clk            (clk),
        .rst_n          (rst_n),
        .stall          (1'b0),
        .flush          (stall | flush | mem_branch_taken),
        .id_pc          (id_pc),
        .id_rs1_data    (id_rs1_data),
        .id_rs2_data    (id_rs2_data),
        .id_imm         (id_imm),
        .id_rs1         (id_rs1),
        .id_rs2         (id_rs2),
        .id_rd          (id_rd),
        .id_alu_op      (id_alu_op),
        .id_alu_src     (id_alu_src),
        .id_mem_read    (id_mem_read),
        .id_mem_write   (id_mem_write),
        .id_reg_write   (id_reg_write),
        .id_mem_to_reg  (id_mem_to_reg),
        .id_branch      (id_branch),
        .id_jump        (id_jump),
        .ex_pc          (ex_pc),
        .ex_rs1_data    (ex_rs1_data),
        .ex_rs2_data    (ex_rs2_data),
        .ex_imm         (ex_imm),
        .ex_rs1         (ex_rs1),
        .ex_rs2         (ex_rs2),
        .ex_rd          (ex_rd),
        .ex_alu_op      (ex_alu_op),
        .ex_alu_src     (ex_alu_src),
        .ex_mem_read    (ex_mem_read),
        .ex_mem_write   (ex_mem_write),
        .ex_reg_write   (ex_reg_write),
        .ex_mem_to_reg  (ex_mem_to_reg),
        .ex_branch      (ex_branch),
        .ex_jump        (ex_jump)
    );

    //=========================================================================
    // Stage 3: Execute (EX)
    //=========================================================================
    execute ex_stage (
        .pc             (ex_pc),
        .rs1_data       (ex_rs1_data),
        .rs2_data       (ex_rs2_data),
        .imm            (ex_imm),
        .alu_op         (ex_alu_op),
        .alu_src        (ex_alu_src),
        .branch         (ex_branch),
        .jump           (ex_jump),
        .forward_a      (forward_a),
        .forward_b      (forward_b),
        .mem_forward    (mem_alu_result),
        .wb_forward     (wb_write_data),
        .alu_result     (ex_alu_result),
        .zero           (ex_zero),
        .branch_target  (ex_branch_target),
        .branch_taken   (ex_branch_taken)
    );
    
    //=========================================================================
    // EX/MEM Pipeline Register
    //=========================================================================
    pipe_reg_ex_mem ex_mem_reg (
        .clk            (clk),
        .rst_n          (rst_n),
        .ex_pc          (ex_pc),
        .ex_alu_result  (ex_alu_result),
        .ex_rs2_data    (ex_rs2_data),
        .ex_rd          (ex_rd),
        .ex_mem_read    (ex_mem_read),
        .ex_mem_write   (ex_mem_write),
        .ex_reg_write   (ex_reg_write),
        .ex_mem_to_reg  (ex_mem_to_reg),
        .ex_branch_taken(ex_branch_taken),
        .ex_branch_target(ex_branch_target),
        .mem_pc         (mem_pc),
        .mem_alu_result (mem_alu_result),
        .mem_rs2_data   (mem_rs2_data),
        .mem_rd         (mem_rd),
        .mem_mem_read   (mem_mem_read),
        .mem_mem_write  (mem_mem_write),
        .mem_reg_write  (mem_reg_write),
        .mem_mem_to_reg (mem_mem_to_reg),
        .mem_branch_taken(mem_branch_taken),
        .mem_branch_target(mem_branch_target)
    );

    //=========================================================================
    // Stage 4: Memory Access (MEM)
    //=========================================================================
    memory_access mem_stage (
        .clk            (clk),
        .rst_n          (rst_n),
        .addr           (mem_alu_result),
        .write_data     (mem_rs2_data),
        .mem_read       (mem_mem_read),
        .mem_write      (mem_mem_write),
        .read_data      (mem_read_data)
    );
    
    //=========================================================================
    // MEM/WB Pipeline Register
    //=========================================================================
    pipe_reg_mem_wb mem_wb_reg (
        .clk            (clk),
        .rst_n          (rst_n),
        .mem_alu_result (mem_alu_result),
        .mem_read_data  (mem_read_data),
        .mem_rd         (mem_rd),
        .mem_reg_write  (mem_reg_write),
        .mem_mem_to_reg (mem_mem_to_reg),
        .wb_alu_result  (wb_alu_result),
        .wb_mem_data    (wb_mem_data),
        .wb_rd          (wb_rd),
        .wb_reg_write   (wb_reg_write),
        .wb_mem_to_reg  (wb_mem_to_reg)
    );

    //=========================================================================
    // Stage 5: Write Back (WB)
    //=========================================================================
    write_back wb_stage (
        .alu_result     (wb_alu_result),
        .mem_data       (wb_mem_data),
        .mem_to_reg     (wb_mem_to_reg),
        .write_data     (wb_write_data)
    );

    //=========================================================================
    // Hazard Detection Unit
    //=========================================================================
    hazard_unit hazard (
        .id_rs1         (id_rs1),
        .id_rs2         (id_rs2),
        .ex_rd          (ex_rd),
        .ex_mem_read    (ex_mem_read),
        .stall          (stall),
        .flush          (flush)
    );

    //=========================================================================
    // Forwarding Unit
    //=========================================================================
    forwarding_unit forward (
        .ex_rs1         (ex_rs1),
        .ex_rs2         (ex_rs2),
        .mem_rd         (mem_rd),
        .mem_reg_write  (mem_reg_write),
        .wb_rd          (wb_rd),
        .wb_reg_write   (wb_reg_write),
        .forward_a      (forward_a),
        .forward_b      (forward_b)
    );

    // Debug outputs
    assign debug_pc    = if_pc;
    assign debug_instr = if_instr;

endmodule


//=============================================================================
// Instruction Fetch Stage
//=============================================================================
module instruction_fetch (
    input  wire        clk,
    input  wire        rst_n,
    input  wire        stall,
    input  wire        branch_taken,
    input  wire [31:0] branch_target,
    output reg  [31:0] pc,
    output wire [31:0] pc_next,
    output wire [31:0] instr
);

    // Instruction Memory (simplified - 256 words)
    reg [31:0] imem [0:255];
    
    // Initialize instruction memory with some test instructions
    initial begin
        // Example: Simple test program
        imem[0] = 32'h00500093;  // addi x1, x0, 5
        imem[1] = 32'h00A00113;  // addi x2, x0, 10
        imem[2] = 32'h002081B3;  // add  x3, x1, x2
        imem[3] = 32'h00308233;  // add  x4, x1, x3
        imem[4] = 32'h004102B3;  // add  x5, x2, x4
        // Fill rest with NOPs
        integer i;
        for (i = 5; i < 256; i = i + 1)
            imem[i] = 32'h00000013;  // NOP (addi x0, x0, 0)
    end

    // PC Logic
    assign pc_next = branch_taken ? branch_target : pc + 4;
    
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            pc <= 32'h0;
        else if (!stall)
            pc <= pc_next;
    end

    // Instruction fetch
    assign instr = imem[pc[9:2]];  // Word-aligned access

endmodule


//=============================================================================
// IF/ID Pipeline Register
//=============================================================================
module pipe_reg_if_id (
    input  wire        clk,
    input  wire        rst_n,
    input  wire        stall,
    input  wire        flush,
    input  wire [31:0] if_pc,
    input  wire [31:0] if_instr,
    output reg  [31:0] id_pc,
    output reg  [31:0] id_instr
);

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            id_pc    <= 32'h0;
            id_instr <= 32'h00000013;  // NOP
        end else if (flush) begin
            id_pc    <= 32'h0;
            id_instr <= 32'h00000013;  // NOP
        end else if (!stall) begin
            id_pc    <= if_pc;
            id_instr <= if_instr;
        end
    end

endmodule


//=============================================================================
// Instruction Decode Stage
//=============================================================================
module instruction_decode (
    input  wire        clk,
    input  wire        rst_n,
    input  wire [31:0] instr,
    input  wire [4:0]  wb_rd,
    input  wire [31:0] wb_write_data,
    input  wire        wb_reg_write,
    output wire [4:0]  rs1,
    output wire [4:0]  rs2,
    output wire [4:0]  rd,
    output wire [31:0] rs1_data,
    output wire [31:0] rs2_data,
    output wire [31:0] imm,
    output wire [3:0]  alu_op,
    output wire        alu_src,
    output wire        mem_read,
    output wire        mem_write,
    output wire        reg_write,
    output wire        mem_to_reg,
    output wire        branch,
    output wire        jump
);

    // Instruction fields
    wire [6:0] opcode = instr[6:0];
    wire [2:0] funct3 = instr[14:12];
    wire [6:0] funct7 = instr[31:25];
    
    assign rs1 = instr[19:15];
    assign rs2 = instr[24:20];
    assign rd  = instr[11:7];

    // Register File (32 registers)
    reg [31:0] regfile [0:31];
    
    integer i;
    initial begin
        for (i = 0; i < 32; i = i + 1)
            regfile[i] = 32'h0;
    end

    // Register write (on falling edge to avoid hazards)
    always @(negedge clk or negedge rst_n) begin
        if (!rst_n) begin
            for (i = 0; i < 32; i = i + 1)
                regfile[i] <= 32'h0;
        end else if (wb_reg_write && wb_rd != 5'h0) begin
            regfile[wb_rd] <= wb_write_data;
        end
    end

    // Register read
    assign rs1_data = (rs1 == 5'h0) ? 32'h0 : regfile[rs1];
    assign rs2_data = (rs2 == 5'h0) ? 32'h0 : regfile[rs2];

    // Immediate generation
    reg [31:0] imm_gen;
    always @(*) begin
        case (opcode)
            7'b0010011,  // I-type (ADDI, etc.)
            7'b0000011:  // Load
                imm_gen = {{20{instr[31]}}, instr[31:20]};
            7'b0100011:  // S-type (Store)
                imm_gen = {{20{instr[31]}}, instr[31:25], instr[11:7]};
            7'b1100011:  // B-type (Branch)
                imm_gen = {{19{instr[31]}}, instr[31], instr[7], instr[30:25], instr[11:8], 1'b0};
            7'b0110111,  // U-type (LUI)
            7'b0010111:  // AUIPC
                imm_gen = {instr[31:12], 12'h0};
            7'b1101111:  // J-type (JAL)
                imm_gen = {{11{instr[31]}}, instr[31], instr[19:12], instr[20], instr[30:21], 1'b0};
            default:
                imm_gen = 32'h0;
        endcase
    end
    assign imm = imm_gen;

    // Control signals
    reg [3:0]  alu_op_reg;
    reg        alu_src_reg;
    reg        mem_read_reg;
    reg        mem_write_reg;
    reg        reg_write_reg;
    reg        mem_to_reg_reg;
    reg        branch_reg;
    reg        jump_reg;

    always @(*) begin
        // Defaults
        alu_op_reg     = 4'b0000;
        alu_src_reg    = 1'b0;
        mem_read_reg   = 1'b0;
        mem_write_reg  = 1'b0;
        reg_write_reg  = 1'b0;
        mem_to_reg_reg = 1'b0;
        branch_reg     = 1'b0;
        jump_reg       = 1'b0;

        case (opcode)
            7'b0110011: begin  // R-type
                reg_write_reg = 1'b1;
                case ({funct7, funct3})
                    10'b0000000_000: alu_op_reg = 4'b0000;  // ADD
                    10'b0100000_000: alu_op_reg = 4'b0001;  // SUB
                    10'b0000000_111: alu_op_reg = 4'b0010;  // AND
                    10'b0000000_110: alu_op_reg = 4'b0011;  // OR
                    10'b0000000_100: alu_op_reg = 4'b0100;  // XOR
                    10'b0000000_001: alu_op_reg = 4'b0101;  // SLL
                    10'b0000000_101: alu_op_reg = 4'b0110;  // SRL
                    10'b0100000_101: alu_op_reg = 4'b0111;  // SRA
                    10'b0000000_010: alu_op_reg = 4'b1000;  // SLT
                    10'b0000000_011: alu_op_reg = 4'b1001;  // SLTU
                    default:        alu_op_reg = 4'b0000;
                endcase
            end
            7'b0010011: begin  // I-type ALU
                reg_write_reg = 1'b1;
                alu_src_reg   = 1'b1;
                case (funct3)
                    3'b000: alu_op_reg = 4'b0000;  // ADDI
                    3'b111: alu_op_reg = 4'b0010;  // ANDI
                    3'b110: alu_op_reg = 4'b0011;  // ORI
                    3'b100: alu_op_reg = 4'b0100;  // XORI
                    3'b001: alu_op_reg = 4'b0101;  // SLLI
                    3'b101: alu_op_reg = (funct7[5]) ? 4'b0111 : 4'b0110;  // SRAI/SRLI
                    3'b010: alu_op_reg = 4'b1000;  // SLTI
                    3'b011: alu_op_reg = 4'b1001;  // SLTIU
                    default: alu_op_reg = 4'b0000;
                endcase
            end
            7'b0000011: begin  // Load
                reg_write_reg  = 1'b1;
                alu_src_reg    = 1'b1;
                mem_read_reg   = 1'b1;
                mem_to_reg_reg = 1'b1;
                alu_op_reg     = 4'b0000;  // ADD for address calc
            end
            7'b0100011: begin  // Store
                alu_src_reg   = 1'b1;
                mem_write_reg = 1'b1;
                alu_op_reg    = 4'b0000;  // ADD for address calc
            end
            7'b1100011: begin  // Branch
                branch_reg = 1'b1;
                case (funct3)
                    3'b000: alu_op_reg = 4'b0001;  // BEQ (SUB)
                    3'b001: alu_op_reg = 4'b0001;  // BNE (SUB)
                    3'b100: alu_op_reg = 4'b1000;  // BLT (SLT)
                    3'b101: alu_op_reg = 4'b1000;  // BGE (SLT)
                    3'b110: alu_op_reg = 4'b1001;  // BLTU (SLTU)
                    3'b111: alu_op_reg = 4'b1001;  // BGEU (SLTU)
                    default: alu_op_reg = 4'b0001;
                endcase
            end
            7'b1101111: begin  // JAL
                reg_write_reg = 1'b1;
                jump_reg      = 1'b1;
            end
            7'b1100111: begin  // JALR
                reg_write_reg = 1'b1;
                alu_src_reg   = 1'b1;
                jump_reg      = 1'b1;
            end
            7'b0110111: begin  // LUI
                reg_write_reg = 1'b1;
                alu_src_reg   = 1'b1;
                alu_op_reg    = 4'b1010;  // Pass immediate
            end
            7'b0010111: begin  // AUIPC
                reg_write_reg = 1'b1;
                alu_src_reg   = 1'b1;
                alu_op_reg    = 4'b1011;  // Add PC + immediate
            end
            default: begin
                // NOP - all signals stay at defaults
            end
        endcase
    end

    assign alu_op     = alu_op_reg;
    assign alu_src    = alu_src_reg;
    assign mem_read   = mem_read_reg;
    assign mem_write  = mem_write_reg;
    assign reg_write  = reg_write_reg;
    assign mem_to_reg = mem_to_reg_reg;
    assign branch     = branch_reg;
    assign jump       = jump_reg;

endmodule


//=============================================================================
// ID/EX Pipeline Register
//=============================================================================
module pipe_reg_id_ex (
    input  wire        clk,
    input  wire        rst_n,
    input  wire        stall,
    input  wire        flush,
    // Inputs from ID
    input  wire [31:0] id_pc,
    input  wire [31:0] id_rs1_data,
    input  wire [31:0] id_rs2_data,
    input  wire [31:0] id_imm,
    input  wire [4:0]  id_rs1,
    input  wire [4:0]  id_rs2,
    input  wire [4:0]  id_rd,
    input  wire [3:0]  id_alu_op,
    input  wire        id_alu_src,
    input  wire        id_mem_read,
    input  wire        id_mem_write,
    input  wire        id_reg_write,
    input  wire        id_mem_to_reg,
    input  wire        id_branch,
    input  wire        id_jump,
    // Outputs to EX
    output reg  [31:0] ex_pc,
    output reg  [31:0] ex_rs1_data,
    output reg  [31:0] ex_rs2_data,
    output reg  [31:0] ex_imm,
    output reg  [4:0]  ex_rs1,
    output reg  [4:0]  ex_rs2,
    output reg  [4:0]  ex_rd,
    output reg  [3:0]  ex_alu_op,
    output reg         ex_alu_src,
    output reg         ex_mem_read,
    output reg         ex_mem_write,
    output reg         ex_reg_write,
    output reg         ex_mem_to_reg,
    output reg         ex_branch,
    output reg         ex_jump
);

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n || flush) begin
            ex_pc         <= 32'h0;
            ex_rs1_data   <= 32'h0;
            ex_rs2_data   <= 32'h0;
            ex_imm        <= 32'h0;
            ex_rs1        <= 5'h0;
            ex_rs2        <= 5'h0;
            ex_rd         <= 5'h0;
            ex_alu_op     <= 4'h0;
            ex_alu_src    <= 1'b0;
            ex_mem_read   <= 1'b0;
            ex_mem_write  <= 1'b0;
            ex_reg_write  <= 1'b0;
            ex_mem_to_reg <= 1'b0;
            ex_branch     <= 1'b0;
            ex_jump       <= 1'b0;
        end else if (!stall) begin
            ex_pc         <= id_pc;
            ex_rs1_data   <= id_rs1_data;
            ex_rs2_data   <= id_rs2_data;
            ex_imm        <= id_imm;
            ex_rs1        <= id_rs1;
            ex_rs2        <= id_rs2;
            ex_rd         <= id_rd;
            ex_alu_op     <= id_alu_op;
            ex_alu_src    <= id_alu_src;
            ex_mem_read   <= id_mem_read;
            ex_mem_write  <= id_mem_write;
            ex_reg_write  <= id_reg_write;
            ex_mem_to_reg <= id_mem_to_reg;
            ex_branch     <= id_branch;
            ex_jump       <= id_jump;
        end
    end

endmodule


//=============================================================================
// Execute Stage
//=============================================================================
module execute (
    input  wire [31:0] pc,
    input  wire [31:0] rs1_data,
    input  wire [31:0] rs2_data,
    input  wire [31:0] imm,
    input  wire [3:0]  alu_op,
    input  wire        alu_src,
    input  wire        branch,
    input  wire        jump,
    input  wire [1:0]  forward_a,
    input  wire [1:0]  forward_b,
    input  wire [31:0] mem_forward,
    input  wire [31:0] wb_forward,
    output wire [31:0] alu_result,
    output wire        zero,
    output wire [31:0] branch_target,
    output wire        branch_taken
);

    // Forwarded operands
    reg [31:0] alu_in_a;
    reg [31:0] alu_in_b_raw;
    wire [31:0] alu_in_b;

    always @(*) begin
        case (forward_a)
            2'b00:   alu_in_a = rs1_data;
            2'b01:   alu_in_a = wb_forward;
            2'b10:   alu_in_a = mem_forward;
            default: alu_in_a = rs1_data;
        endcase
    end

    always @(*) begin
        case (forward_b)
            2'b00:   alu_in_b_raw = rs2_data;
            2'b01:   alu_in_b_raw = wb_forward;
            2'b10:   alu_in_b_raw = mem_forward;
            default: alu_in_b_raw = rs2_data;
        endcase
    end

    assign alu_in_b = alu_src ? imm : alu_in_b_raw;

    // ALU
    reg [31:0] alu_out;
    always @(*) begin
        case (alu_op)
            4'b0000: alu_out = alu_in_a + alu_in_b;                    // ADD
            4'b0001: alu_out = alu_in_a - alu_in_b;                    // SUB
            4'b0010: alu_out = alu_in_a & alu_in_b;                    // AND
            4'b0011: alu_out = alu_in_a | alu_in_b;                    // OR
            4'b0100: alu_out = alu_in_a ^ alu_in_b;                    // XOR
            4'b0101: alu_out = alu_in_a << alu_in_b[4:0];              // SLL
            4'b0110: alu_out = alu_in_a >> alu_in_b[4:0];              // SRL
            4'b0111: alu_out = $signed(alu_in_a) >>> alu_in_b[4:0];    // SRA
            4'b1000: alu_out = ($signed(alu_in_a) < $signed(alu_in_b)) ? 32'h1 : 32'h0;  // SLT
            4'b1001: alu_out = (alu_in_a < alu_in_b) ? 32'h1 : 32'h0;  // SLTU
            4'b1010: alu_out = alu_in_b;                               // Pass immediate (LUI)
            4'b1011: alu_out = pc + alu_in_b;                          // PC + imm (AUIPC)
            default: alu_out = 32'h0;
        endcase
    end

    assign alu_result = jump ? (pc + 4) : alu_out;  // For JAL/JALR, store return address
    assign zero = (alu_out == 32'h0);

    // Branch target calculation
    assign branch_target = pc + imm;
    
    // Branch decision
    wire branch_eq  = zero;
    wire branch_ne  = ~zero;
    wire branch_lt  = alu_out[0];  // SLT result
    wire branch_ge  = ~alu_out[0];
    
    assign branch_taken = jump | (branch & (branch_eq | branch_ne));

endmodule


//=============================================================================
// EX/MEM Pipeline Register
//=============================================================================
module pipe_reg_ex_mem (
    input  wire        clk,
    input  wire        rst_n,
    // Inputs from EX
    input  wire [31:0] ex_pc,
    input  wire [31:0] ex_alu_result,
    input  wire [31:0] ex_rs2_data,
    input  wire [4:0]  ex_rd,
    input  wire        ex_mem_read,
    input  wire        ex_mem_write,
    input  wire        ex_reg_write,
    input  wire        ex_mem_to_reg,
    input  wire        ex_branch_taken,
    input  wire [31:0] ex_branch_target,
    // Outputs to MEM
    output reg  [31:0] mem_pc,
    output reg  [31:0] mem_alu_result,
    output reg  [31:0] mem_rs2_data,
    output reg  [4:0]  mem_rd,
    output reg         mem_mem_read,
    output reg         mem_mem_write,
    output reg         mem_reg_write,
    output reg         mem_mem_to_reg,
    output reg         mem_branch_taken,
    output reg  [31:0] mem_branch_target
);

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            mem_pc            <= 32'h0;
            mem_alu_result    <= 32'h0;
            mem_rs2_data      <= 32'h0;
            mem_rd            <= 5'h0;
            mem_mem_read      <= 1'b0;
            mem_mem_write     <= 1'b0;
            mem_reg_write     <= 1'b0;
            mem_mem_to_reg    <= 1'b0;
            mem_branch_taken  <= 1'b0;
            mem_branch_target <= 32'h0;
        end else begin
            mem_pc            <= ex_pc;
            mem_alu_result    <= ex_alu_result;
            mem_rs2_data      <= ex_rs2_data;
            mem_rd            <= ex_rd;
            mem_mem_read      <= ex_mem_read;
            mem_mem_write     <= ex_mem_write;
            mem_reg_write     <= ex_reg_write;
            mem_mem_to_reg    <= ex_mem_to_reg;
            mem_branch_taken  <= ex_branch_taken;
            mem_branch_target <= ex_branch_target;
        end
    end

endmodule


//=============================================================================
// Memory Access Stage
//=============================================================================
module memory_access (
    input  wire        clk,
    input  wire        rst_n,
    input  wire [31:0] addr,
    input  wire [31:0] write_data,
    input  wire        mem_read,
    input  wire        mem_write,
    output wire [31:0] read_data
);

    // Data Memory (simplified - 256 words)
    reg [31:0] dmem [0:255];
    
    integer i;
    initial begin
        for (i = 0; i < 256; i = i + 1)
            dmem[i] = 32'h0;
    end

    // Memory write
    always @(posedge clk) begin
        if (mem_write)
            dmem[addr[9:2]] <= write_data;
    end

    // Memory read
    assign read_data = mem_read ? dmem[addr[9:2]] : 32'h0;

endmodule


//=============================================================================
// MEM/WB Pipeline Register
//=============================================================================
module pipe_reg_mem_wb (
    input  wire        clk,
    input  wire        rst_n,
    // Inputs from MEM
    input  wire [31:0] mem_alu_result,
    input  wire [31:0] mem_read_data,
    input  wire [4:0]  mem_rd,
    input  wire        mem_reg_write,
    input  wire        mem_mem_to_reg,
    // Outputs to WB
    output reg  [31:0] wb_alu_result,
    output reg  [31:0] wb_mem_data,
    output reg  [4:0]  wb_rd,
    output reg         wb_reg_write,
    output reg         wb_mem_to_reg
);

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            wb_alu_result <= 32'h0;
            wb_mem_data   <= 32'h0;
            wb_rd         <= 5'h0;
            wb_reg_write  <= 1'b0;
            wb_mem_to_reg <= 1'b0;
        end else begin
            wb_alu_result <= mem_alu_result;
            wb_mem_data   <= mem_read_data;
            wb_rd         <= mem_rd;
            wb_reg_write  <= mem_reg_write;
            wb_mem_to_reg <= mem_mem_to_reg;
        end
    end

endmodule


//=============================================================================
// Write Back Stage
//=============================================================================
module write_back (
    input  wire [31:0] alu_result,
    input  wire [31:0] mem_data,
    input  wire        mem_to_reg,
    output wire [31:0] write_data
);

    assign write_data = mem_to_reg ? mem_data : alu_result;

endmodule


//=============================================================================
// Hazard Detection Unit
//=============================================================================
module hazard_unit (
    input  wire [4:0]  id_rs1,
    input  wire [4:0]  id_rs2,
    input  wire [4:0]  ex_rd,
    input  wire        ex_mem_read,
    output wire        stall,
    output wire        flush
);

    // Load-use hazard detection
    wire load_use_hazard = ex_mem_read && 
                           ((ex_rd == id_rs1) || (ex_rd == id_rs2)) && 
                           (ex_rd != 5'h0);
    
    assign stall = load_use_hazard;
    assign flush = 1'b0;

endmodule


//=============================================================================
// Forwarding Unit
//=============================================================================
module forwarding_unit (
    input  wire [4:0]  ex_rs1,
    input  wire [4:0]  ex_rs2,
    input  wire [4:0]  mem_rd,
    input  wire        mem_reg_write,
    input  wire [4:0]  wb_rd,
    input  wire        wb_reg_write,
    output reg  [1:0]  forward_a,
    output reg  [1:0]  forward_b
);

    // Forward A (for rs1)
    always @(*) begin
        if (mem_reg_write && (mem_rd != 5'h0) && (mem_rd == ex_rs1))
            forward_a = 2'b10;  // Forward from MEM stage
        else if (wb_reg_write && (wb_rd != 5'h0) && (wb_rd == ex_rs1))
            forward_a = 2'b01;  // Forward from WB stage
        else
            forward_a = 2'b00;  // No forwarding
    end

    // Forward B (for rs2)
    always @(*) begin
        if (mem_reg_write && (mem_rd != 5'h0) && (mem_rd == ex_rs2))
            forward_b = 2'b10;  // Forward from MEM stage
        else if (wb_reg_write && (wb_rd != 5'h0) && (wb_rd == ex_rs2))
            forward_b = 2'b01;  // Forward from WB stage
        else
            forward_b = 2'b00;  // No forwarding
    end

endmodule


//=============================================================================
// Testbench
//=============================================================================
module cpu_pipeline_tb;

    reg         clk;
    reg         rst_n;
    wire [31:0] debug_pc;
    wire [31:0] debug_instr;

    // Instantiate CPU
    cpu_pipeline uut (
        .clk        (clk),
        .rst_n      (rst_n),
        .debug_pc   (debug_pc),
        .debug_instr(debug_instr)
    );

    // Clock generation (10ns period)
    initial begin
        clk = 0;
        forever #5 clk = ~clk;
    end

    // Test sequence
    initial begin
        // Initialize
        rst_n = 0;
        #20;
        rst_n = 1;
        
        // Run for some cycles
        #500;
        
        // Display register contents
        $display("\n=== Register File Contents ===");
        $display("x1 = %d", uut.id_stage.regfile[1]);
        $display("x2 = %d", uut.id_stage.regfile[2]);
        $display("x3 = %d", uut.id_stage.regfile[3]);
        $display("x4 = %d", uut.id_stage.regfile[4]);
        $display("x5 = %d", uut.id_stage.regfile[5]);
        
        $display("\n=== Simulation Complete ===");
        $finish;
    end

    // Monitor
    initial begin
        $monitor("Time=%0t PC=%h Instr=%h", $time, debug_pc, debug_instr);
    end

endmodule
